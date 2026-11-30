//! Test helpers: scratch directories under the cargo target dir, test-data paths, and tiny
//! in-process HTTP and FTP servers on 127.0.0.1.
#![allow(dead_code)]

use std::collections::HashMap;
use std::io::{BufRead, BufReader, Write};
use std::net::{SocketAddr, TcpListener, TcpStream};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU32, Ordering};
use std::sync::mpsc::Receiver;
use std::sync::{Arc, Mutex};

/// A fresh directory, removed when dropped.
pub struct Scratch(pub PathBuf);

impl Scratch {
    pub fn new(tag: &str) -> Scratch {
        static SEQ: AtomicU32 = AtomicU32::new(0);
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!(
            "{tag}-{}-{}",
            std::process::id(),
            SEQ.fetch_add(1, Ordering::Relaxed)
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        Scratch(dir)
    }
    pub fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// A file of `tests/data`.
pub fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name)
}

pub fn read_data(name: &str) -> Vec<u8> {
    std::fs::read(data(name)).unwrap()
}

/// A fixture of `tests/fixtures`, parsed.
pub fn fixture(name: &str) -> serde_json::Value {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures").join(name);
    serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap()
}

/// `$DOPPIO_DATA/<rel>` (default: `data` at the workspace root), or `None` with a note on stderr
/// when the file is not there: the caller skips.
pub fn big_data(rel: &str) -> Option<PathBuf> {
    let root = std::env::var_os("DOPPIO_DATA")
        .map_or_else(|| PathBuf::from(concat!(env!("CARGO_MANIFEST_DIR"), "/../../data")), PathBuf::from);
    let path = root.join(rel);
    if path.exists() {
        Some(path)
    } else {
        eprintln!("SKIP: {} not found (set DOPPIO_DATA)", path.display());
        None
    }
}

/// All files below `dir`, relative, sorted.
pub fn tree(dir: &Path) -> Vec<String> {
    fn walk(root: &Path, dir: &Path, out: &mut Vec<String>) {
        for entry in std::fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                walk(root, &path, out);
            } else {
                out.push(path.strip_prefix(root).unwrap().to_string_lossy().replace('\\', "/"));
            }
        }
    }
    let mut out = Vec::new();
    if dir.exists() {
        walk(dir, dir, &mut out);
    }
    out.sort();
    out
}

// ---------------------------------------------------------------------------------------------
// HTTP

/// What the server answers on a path.
#[derive(Clone)]
pub enum Route {
    /// 200 with this body (206 for a Range request).
    Body(Vec<u8>),
    /// 302 to this location.
    Redirect(String),
    /// This status with a short HTML body.
    Status(u16),
    /// 200 announcing twice the bytes it then sends before closing.
    Truncated(Vec<u8>),
    /// Truncated like that for the next `n` requests, then the full body.
    Flaky(usize, Vec<u8>),
    /// 200 with this body, pausing half-way until the test sends on the channel.
    Paused(Vec<u8>, Arc<Mutex<Receiver<()>>>),
}

pub struct Request {
    pub path: String,
    /// Header names in lower case.
    pub headers: Vec<(String, String)>,
}

#[derive(Clone)]
pub struct Http {
    pub addr: SocketAddr,
    routes: Arc<Mutex<HashMap<String, Route>>>,
    log: Arc<Mutex<Vec<Request>>>,
}

impl Http {
    pub fn start() -> Http {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let server = Http { addr: listener.local_addr().unwrap(), routes: Default::default(), log: Default::default() };
        let shared = server.clone();
        std::thread::spawn(move || {
            for stream in listener.incoming().flatten() {
                let shared = shared.clone();
                std::thread::spawn(move || {
                    let _ = shared.serve(stream);
                });
            }
        });
        server
    }

    pub fn url(&self, path: &str) -> String {
        format!("http://{}{path}", self.addr)
    }

    pub fn set(&self, path: &str, route: Route) {
        self.routes.lock().unwrap().insert(path.to_string(), route);
    }

    pub fn body(&self, path: &str, body: &[u8]) {
        self.set(path, Route::Body(body.to_vec()));
    }

    /// Number of requests received for `path`.
    pub fn hits(&self, path: &str) -> usize {
        self.log.lock().unwrap().iter().filter(|r| r.path == path).count()
    }

    pub fn total_hits(&self) -> usize {
        self.log.lock().unwrap().len()
    }

    /// Headers of the last request for `path`.
    pub fn last_headers(&self, path: &str) -> Vec<(String, String)> {
        self.log.lock().unwrap().iter().rev().find(|r| r.path == path).unwrap().headers.clone()
    }

    fn serve(&self, stream: TcpStream) -> std::io::Result<()> {
        let mut reader = BufReader::new(stream.try_clone()?);
        let mut line = String::new();
        reader.read_line(&mut line)?;
        let path = line.split_whitespace().nth(1).unwrap_or("/").to_string();
        let mut headers = Vec::new();
        loop {
            let mut header = String::new();
            if reader.read_line(&mut header)? == 0 || header.trim().is_empty() {
                break;
            }
            if let Some((name, value)) = header.split_once(':') {
                headers.push((name.trim().to_ascii_lowercase(), value.trim().to_string()));
            }
        }
        let range = headers.iter().find(|(n, _)| n == "range").map(|(_, v)| v.clone());
        let route = {
            let mut routes = self.routes.lock().unwrap();
            match routes.get(&path).cloned() {
                Some(Route::Flaky(0, body)) => Some(Route::Body(body)),
                Some(Route::Flaky(n, body)) => {
                    routes.insert(path.clone(), Route::Flaky(n - 1, body.clone()));
                    Some(Route::Truncated(body))
                }
                other => other,
            }
        };
        self.log.lock().unwrap().push(Request { path, headers });

        let mut out = stream;
        let head = |status: &str, len: usize, extra: &str| {
            format!("HTTP/1.1 {status}\r\nContent-Length: {len}\r\nConnection: close\r\n{extra}\r\n")
        };
        match route {
            Some(Route::Body(body)) => match range.and_then(|r| parse_range(&r, body.len())) {
                Some((a, b)) => {
                    let extra = format!("Content-Range: bytes {a}-{b}/{}\r\n", body.len());
                    out.write_all(head("206 Partial Content", b - a + 1, &extra).as_bytes())?;
                    out.write_all(&body[a..=b])?;
                }
                None => {
                    out.write_all(head("200 OK", body.len(), "").as_bytes())?;
                    out.write_all(&body)?;
                }
            },
            Some(Route::Redirect(to)) => {
                out.write_all(head("302 Found", 0, &format!("Location: {to}\r\n")).as_bytes())?
            }
            Some(Route::Truncated(body)) => {
                out.write_all(head("200 OK", body.len() * 2, "").as_bytes())?;
                out.write_all(&body)?;
            }
            Some(Route::Flaky(..)) => unreachable!("resolved above"),
            Some(Route::Paused(body, gate)) => {
                out.write_all(head("200 OK", body.len(), "").as_bytes())?;
                out.write_all(&body[..body.len() / 2])?;
                out.flush()?;
                let _ = gate.lock().unwrap().recv();
                out.write_all(&body[body.len() / 2..])?;
            }
            Some(Route::Status(code)) => {
                let body = b"<html><body>error</body></html>";
                out.write_all(head(&format!("{code} Error"), body.len(), "").as_bytes())?;
                out.write_all(body)?;
            }
            None => {
                let body = b"<html><body>not found</body></html>";
                out.write_all(head("404 Not Found", body.len(), "").as_bytes())?;
                out.write_all(body)?;
            }
        }
        out.flush()
    }
}

/// `bytes=a-b` clipped to a body of `len` bytes.
fn parse_range(header: &str, len: usize) -> Option<(usize, usize)> {
    let (a, b) = header.strip_prefix("bytes=")?.split_once('-')?;
    let (a, b): (usize, usize) = (a.parse().ok()?, b.parse().ok()?);
    (a < len).then(|| (a, b.min(len - 1)))
}

// ---------------------------------------------------------------------------------------------
// FTP

/// A minimal anonymous FTP server. With `epsv` false it refuses EPSV, so clients must fall back
/// to PASV. Returns its address and a log of the commands received.
pub fn ftp_server(files: HashMap<String, Vec<u8>>, epsv: bool) -> (SocketAddr, Arc<Mutex<Vec<String>>>) {
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    let addr = listener.local_addr().unwrap();
    let log = Arc::new(Mutex::new(Vec::new()));
    let shared_log = log.clone();
    std::thread::spawn(move || {
        for ctrl in listener.incoming().flatten() {
            let _ = ftp_session(ctrl, &files, epsv, &shared_log);
        }
    });
    (addr, log)
}

fn ftp_session(
    ctrl: TcpStream,
    files: &HashMap<String, Vec<u8>>,
    epsv: bool,
    log: &Mutex<Vec<String>>,
) -> std::io::Result<()> {
    let mut reader = BufReader::new(ctrl.try_clone()?);
    let mut out = ctrl;
    let mut data: Option<TcpListener> = None;
    out.write_all(b"220-test server\r\n220 ready\r\n")?;
    loop {
        let mut line = String::new();
        if reader.read_line(&mut line)? == 0 {
            return Ok(());
        }
        let line = line.trim_end().to_string();
        log.lock().unwrap().push(line.clone());
        let (cmd, arg) = line.split_once(' ').unwrap_or((&line, ""));
        match cmd {
            "USER" => out.write_all(b"331 password please\r\n")?,
            "PASS" => out.write_all(b"230-welcome\r\n this line is free text\r\n230 logged in\r\n")?,
            "TYPE" => out.write_all(b"200 binary\r\n")?,
            "EPSV" if epsv => {
                let l = TcpListener::bind("127.0.0.1:0")?;
                let port = l.local_addr()?.port();
                data = Some(l);
                out.write_all(format!("229 Entering Extended Passive Mode (|||{port}|)\r\n").as_bytes())?;
            }
            "PASV" => {
                let l = TcpListener::bind("127.0.0.1:0")?;
                let port = l.local_addr()?.port();
                data = Some(l);
                // advertise an unroutable address, as servers behind NAT do: clients must ignore it
                let reply = format!("227 Entering Passive Mode (10,0,0,1,{},{})\r\n", port / 256, port % 256);
                out.write_all(reply.as_bytes())?;
            }
            "RETR" => match (files.get(arg), data.take()) {
                (Some(body), Some(listener)) => {
                    out.write_all(b"150 opening data connection\r\n")?;
                    let (mut conn, _) = listener.accept()?;
                    let sent = conn.write_all(body);
                    drop(conn);
                    // a client that only wanted the head has closed the data connection already
                    out.write_all(if sent.is_ok() { b"226 done\r\n" } else { b"426 aborted\r\n" })?;
                }
                _ => out.write_all(b"550 no such file\r\n")?,
            },
            "QUIT" => {
                out.write_all(b"221 bye\r\n")?;
                return Ok(());
            }
            _ => out.write_all(b"500 unknown command\r\n")?,
        }
    }
}
