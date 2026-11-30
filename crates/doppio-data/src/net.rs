//! Transport: blocking HTTP(S) through ureq, plus a minimal anonymous passive-mode FTP client
//! (std only) for the archives that still have no HTTP door (ESA GSSC).

use std::io::{BufRead, BufReader, Read, Write};
use std::net::{SocketAddr, TcpStream, ToSocketAddrs};
use std::time::Duration;

use doppio_core::Error;

/// Sent with every request: program name and version, nothing about the user or the machine.
pub const USER_AGENT: &str = concat!("doppio/", env!("CARGO_PKG_VERSION"));

/// Give up when a server does not answer, or stalls, for this long. There is deliberately no
/// limit on the total transfer time: a 120 MB kernel on a slow line is not an error.
const STALL: Duration = Duration::from_secs(60);

pub(crate) fn agent() -> ureq::Agent {
    use ureq::tls::{RootCerts, TlsConfig};
    // Default: the bundled Mozilla roots. DOPPIO_NATIVE_TLS=1 trusts the operating system's
    // certificate store instead, which is what a network with a TLS-inspecting proxy needs.
    let native = std::env::var_os("DOPPIO_NATIVE_TLS").is_some_and(|v| v == "1");
    let roots = if native { RootCerts::PlatformVerifier } else { RootCerts::WebPki };
    ureq::Agent::config_builder()
        .tls_config(TlsConfig::builder().root_certs(roots).build())
        .user_agent(USER_AGENT)
        // files are stored exactly as served: no transparent content decoding
        .accept_encoding("identity")
        .timeout_connect(Some(STALL))
        .timeout_recv_response(Some(STALL))
        .timeout_per_read(Some(STALL))
        .max_redirects(10)
        .build()
        .into()
}

/// A failed transfer: worth another try (connection trouble, timeout, 5xx) or not (4xx).
pub(crate) enum Fail {
    Transient(String),
    Fatal(String),
}

impl From<std::io::Error> for Fail {
    fn from(e: std::io::Error) -> Fail {
        Fail::Transient(e.to_string())
    }
}

impl From<ureq::Error> for Fail {
    fn from(e: ureq::Error) -> Fail {
        match e {
            ureq::Error::StatusCode(code) if code < 500 && code != 408 && code != 429 => Fail::Fatal(e.to_string()),
            _ => Fail::Transient(e.to_string()),
        }
    }
}

impl Fail {
    /// As the workspace error: transient failures are `Error::Io` (so that callers can tell
    /// them apart and retry), definitive ones `Error::Other`.
    pub(crate) fn into_error(self, url: &str) -> Error {
        match self {
            // a proxy that re-signs TLS presents a certificate the bundled roots do not know
            Fail::Transient(why) if why.contains("UnknownIssuer") => Error::Io(std::io::Error::other(format!(
                "download {url}: {why} (behind a TLS-inspecting proxy? DOPPIO_NATIVE_TLS=1 trusts the system certificate store)"
            ))),
            Fail::Transient(why) => Error::Io(std::io::Error::other(format!("download {url}: {why}"))),
            Fail::Fatal(why) => Error::Other(format!("download {url}: {why}")),
        }
    }
}

/// `host[:port]` of a URL; `-` for text that is not one.
pub fn host(url: &str) -> &str {
    url.split("://").nth(1).and_then(|rest| rest.split('/').next()).unwrap_or("-")
}

/// A sink that says how much went through it: bytes so far, and the total if the server gave one.
struct Counted<'a> {
    sink: &'a mut dyn Write,
    done: u64,
    total: Option<u64>,
    progress: &'a dyn Fn(u64, Option<u64>),
}

impl Write for Counted<'_> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        let n = self.sink.write(buf)?;
        self.done += n as u64;
        (self.progress)(self.done, self.total);
        Ok(n)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.sink.flush()
    }
}

/// Stream the whole of `url` into `sink`; returns the number of bytes written. `progress` is told
/// the bytes so far and the size the server announced (HTTP `Content-Length`; FTP states none)
/// after every chunk, from this thread.
pub(crate) fn download(
    agent: &ureq::Agent,
    url: &str,
    sink: &mut dyn Write,
    progress: &dyn Fn(u64, Option<u64>),
) -> Result<u64, Fail> {
    let mut sink = Counted { sink, done: 0, total: None, progress };
    if url.starts_with("ftp://") {
        return ftp_retr(url, &mut sink, u64::MAX);
    }
    let mut resp = agent.get(url).call()?;
    sink.total = resp.body().content_length();
    progress(0, sink.total);
    let n = std::io::copy(&mut resp.body_mut().as_reader(), &mut sink)?;
    match sink.total {
        Some(len) if len != n => Err(Fail::Transient(format!("truncated: {n} of {len} bytes"))),
        _ => Ok(n),
    }
}

/// The first `n` bytes of `url` (a Range request over HTTP, an aborted transfer over FTP) and the
/// total size when the server states it.
pub(crate) fn head(agent: &ureq::Agent, url: &str, n: u64) -> Result<(Vec<u8>, Option<u64>), Fail> {
    let mut buf = Vec::new();
    if url.starts_with("ftp://") {
        ftp_retr(url, &mut buf, n)?;
        return Ok((buf, None));
    }
    let mut resp = agent.get(url).header("Range", format!("bytes=0-{}", n - 1)).call()?;
    let total = match resp.headers().get("content-range").and_then(|v| v.to_str().ok()) {
        // "bytes 0-1023/32726016"
        Some(range) => range.rsplit('/').next().and_then(|s| s.trim().parse().ok()),
        None => resp.body().content_length(),
    };
    resp.body_mut().as_reader().take(n).read_to_end(&mut buf)?;
    Ok((buf, total))
}

// ---------------------------------------------------------------------------------------------
// FTP

type Ftp<T> = Result<T, Fail>;

fn garbled(what: &str) -> Fail {
    Fail::Transient(format!("ftp: {what}"))
}

/// Read one (possibly multi-line) reply; returns its code and last line.
fn ftp_reply(ctrl: &mut BufReader<TcpStream>) -> Ftp<(u16, String)> {
    loop {
        let mut line = String::new();
        if ctrl.read_line(&mut line)? == 0 {
            return Err(garbled("connection closed by server"));
        }
        // the last line of a reply is "ddd text"; continuation lines are "ddd-text" or free text
        if line.len() >= 4
            && line.as_bytes()[3] == b' '
            && let Ok(code) = line[..3].parse()
        {
            return Ok((code, line.trim_end().to_string()));
        }
    }
}

fn ftp_cmd(ctrl: &mut BufReader<TcpStream>, cmd: &str) -> Ftp<(u16, String)> {
    ctrl.get_mut().write_all(format!("{cmd}\r\n").as_bytes())?;
    ftp_reply(ctrl)
}

/// The reply text if its code is one of `ok`; 5yz replies are permanent failures (no such file).
fn ftp_expect(reply: (u16, String), ok: &[u16]) -> Ftp<String> {
    match reply {
        (code, text) if ok.contains(&code) => Ok(text),
        (code, text) if code >= 500 => Err(Fail::Fatal(format!("ftp: {text}"))),
        (_, text) => Err(Fail::Transient(format!("ftp: {text}"))),
    }
}

fn connect(addr: SocketAddr) -> std::io::Result<TcpStream> {
    let s = TcpStream::connect_timeout(&addr, STALL)?;
    s.set_read_timeout(Some(STALL))?;
    s.set_write_timeout(Some(STALL))?;
    Ok(s)
}

/// Anonymous binary `RETR` of `ftp://host[:port]/path` into `sink`, stopping after `limit` bytes.
fn ftp_retr(url: &str, sink: &mut dyn Write, limit: u64) -> Ftp<u64> {
    let bad_url = || Fail::Fatal("not an ftp://host/path url".into());
    let (host, path) = url.strip_prefix("ftp://").and_then(|rest| rest.split_once('/')).ok_or_else(bad_url)?;
    let host_port = if host.contains(':') { host.to_string() } else { format!("{host}:21") };
    let addr = host_port.to_socket_addrs()?.next().ok_or_else(|| garbled("host does not resolve"))?;

    let mut ctrl = BufReader::new(connect(addr)?);
    ftp_expect(ftp_reply(&mut ctrl)?, &[220])?;
    let user = ftp_cmd(&mut ctrl, "USER anonymous")?;
    if user.0 == 331 {
        ftp_expect(ftp_cmd(&mut ctrl, "PASS anonymous@")?, &[230, 202])?;
    } else {
        ftp_expect(user, &[230])?;
    }
    ftp_expect(ftp_cmd(&mut ctrl, "TYPE I")?, &[200])?;

    // Passive mode. Only the port of the reply is used, never its address: servers behind NAT
    // advertise unroutable ones, and the data connection belongs on the control host anyway.
    let epsv = ftp_cmd(&mut ctrl, "EPSV")?;
    let port: u16 = if epsv.0 == 229 {
        // "229 Entering Extended Passive Mode (|||50123|)"
        epsv.1.rsplit("|||").next().and_then(|s| s.split('|').next()).and_then(|p| p.parse().ok())
    } else {
        // "227 Entering Passive Mode (h1,h2,h3,h4,p1,p2)"
        let pasv = ftp_expect(ftp_cmd(&mut ctrl, "PASV")?, &[227])?;
        let digits: Vec<u16> = pasv
            .rsplit('(')
            .next()
            .unwrap_or("")
            .split(|c: char| !c.is_ascii_digit())
            .filter_map(|s| s.parse().ok())
            .collect();
        (digits.len() >= 6 && digits[4] < 256 && digits[5] < 256).then(|| digits[4] * 256 + digits[5])
    }
    .ok_or_else(|| garbled("cannot parse the passive-mode reply"))?;

    let mut data = connect(SocketAddr::new(addr.ip(), port))?;
    ftp_expect(ftp_cmd(&mut ctrl, &format!("RETR /{path}"))?, &[125, 150])?;
    let n = std::io::copy(&mut (&mut data).take(limit), sink)?;
    drop(data);
    if n < limit {
        // a complete transfer must be acknowledged, otherwise the file may be truncated
        ftp_expect(ftp_reply(&mut ctrl)?, &[226, 250])?;
    }
    let _ = ctrl.get_mut().write_all(b"QUIT\r\n");
    Ok(n)
}
