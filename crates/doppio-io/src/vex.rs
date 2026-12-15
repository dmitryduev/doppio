//! VEX 1.5 parser: a generic tree (blocks -> defs/scans -> statements with fields).
//!
//! Grammar actually handled (enough for SCHED, log2vex and hand-edited `.vix` files):
//! * `*` starts a comment that runs to the end of the line, except inside a quoted string;
//! * statements end with `;` and may span lines or share a line;
//! * `$NAME;` opens a block; `def name; ... enddef;` and `scan name; ... endscan;` group statements;
//! * a statement is `key = field : field : ...`; a link is `ref $BLOCK = name : qualifier : ...` and is
//!   stored as a statement whose key is `"ref $BLOCK"`;
//! * a field may be a quoted string (`"JIVE + METSAHOVI"`). A `"` only opens a string at the start of
//!   a field: the arc-second mark in `dec = -11d43'44.1";` is an ordinary character;
//! * the lines between `start_literal(<string>);` and the line that starts with
//!   `end_literal(<string>);` are free text ("Literal Block Construct" of the VEX 1.5 definition:
//!   any character, parsing outside the format) and are skipped; the two statements stay in the tree.
//!
//! Nothing is interpreted here and nothing but the text of literal blocks is dropped: blocks the
//! typed view does not know (`$TAPELOG_OBS`, `$BITSTREAMS`, ...) stay available through [`Vex::block`].

use doppio_core::{Error, Result};

/// One `key = f1 : f2 : ...;` statement. Fields are trimmed, quotes removed, otherwise verbatim
/// (units and `&` link markers included).
#[derive(Clone, Debug, PartialEq)]
pub struct Statement {
    /// Parameter name; `"ref $FREQ"` for links; the whole text for a statement without `=`.
    pub key: String,
    pub fields: Vec<String>,
    /// 1-based line of the first character of the statement.
    pub line: usize,
}

/// A `def` or `scan` group.
#[derive(Clone, Debug, PartialEq)]
pub struct Def {
    pub name: String,
    /// True for `scan ... endscan`.
    pub is_scan: bool,
    pub statements: Vec<Statement>,
    pub line: usize,
}

/// A `$BLOCK`: statements that sit directly in the block (as in `$GLOBAL`) and its defs/scans, in file order.
#[derive(Clone, Debug, PartialEq)]
pub struct Block {
    /// Block name without the `$`.
    pub name: String,
    pub statements: Vec<Statement>,
    pub defs: Vec<Def>,
}

/// A parsed VEX file.
#[derive(Clone, Debug, PartialEq)]
pub struct Vex {
    /// Value of the `VEX_rev` header, e.g. `"1.5"`.
    pub rev: String,
    pub blocks: Vec<Block>,
}

/// First statement with the given key.
pub fn first<'a>(statements: &'a [Statement], key: &str) -> Option<&'a Statement> {
    statements.iter().find(|s| s.key == key)
}

/// All statements with the given key, in file order.
pub fn all<'a>(statements: &'a [Statement], key: &'a str) -> impl Iterator<Item = &'a Statement> {
    statements.iter().filter(move |s| s.key == key)
}

impl Def {
    /// First statement of the def with the given key.
    pub fn first(&self, key: &str) -> Option<&Statement> {
        first(&self.statements, key)
    }
    /// All statements of the def with the given key, in file order.
    pub fn all<'a>(&'a self, key: &'a str) -> impl Iterator<Item = &'a Statement> {
        all(&self.statements, key)
    }
}

impl Block {
    /// The def or scan called `name`.
    pub fn def(&self, name: &str) -> Option<&Def> {
        self.defs.iter().find(|d| d.name == name)
    }
}

impl Vex {
    /// Parse the text of a VEX file (LF or CRLF line ends).
    pub fn parse(text: &str) -> Result<Vex> {
        let mut vex = Vex { rev: String::new(), blocks: Vec::new() };
        let mut open_def = false;
        for (line, raw) in split_statements(text)? {
            let fail = |detail: &str| Error::parse("VEX", format!("line {line}: {detail}: {raw:?}"));
            if let Some(name) = raw.strip_prefix('$') {
                if open_def {
                    return Err(fail("block starts inside an unterminated def/scan"));
                }
                vex.blocks.push(Block { name: name.trim().to_string(), statements: Vec::new(), defs: Vec::new() });
                continue;
            }
            let (word, rest) = raw.split_once(char::is_whitespace).unwrap_or((&raw, ""));
            if matches!(word, "def" | "scan") && !rest.contains('=') {
                let block = vex.blocks.last_mut().ok_or_else(|| fail("def outside a block"))?;
                if open_def || rest.trim().is_empty() {
                    return Err(fail("nested or unnamed def/scan"));
                }
                let name = rest.trim().to_string();
                block.defs.push(Def { name, is_scan: word == "scan", statements: Vec::new(), line });
                open_def = true;
                continue;
            }
            if matches!(raw.as_str(), "enddef" | "endscan") {
                let is_scan = vex.blocks.last().and_then(|b| b.defs.last()).map(|d| d.is_scan);
                if !open_def || is_scan != Some(raw == "endscan") {
                    return Err(fail("unmatched enddef/endscan"));
                }
                open_def = false;
                continue;
            }
            let statement = parse_statement(&raw, line);
            match vex.blocks.last_mut() {
                None if statement.key == "VEX_rev" && statement.fields.len() == 1 => {
                    vex.rev = statement.fields[0].clone()
                }
                None => return Err(fail("statement before the first block")),
                Some(block) => match block.defs.last_mut() {
                    Some(def) if open_def => def.statements.push(statement),
                    _ => block.statements.push(statement),
                },
            }
        }
        if open_def {
            return Err(Error::parse("VEX", "unterminated def/scan at end of file"));
        }
        if vex.rev.is_empty() {
            return Err(Error::parse("VEX", "missing VEX_rev header"));
        }
        Ok(vex)
    }

    /// The block `$name` (name given without the `$`), if the file has it.
    pub fn block(&self, name: &str) -> Option<&Block> {
        self.blocks.iter().find(|b| b.name == name)
    }

    /// The def `name` of block `$block`; an error names what is missing.
    pub fn def(&self, block: &str, name: &str) -> Result<&Def> {
        self.block(block)
            .and_then(|b| b.def(name))
            .ok_or_else(|| Error::Missing(format!("VEX def {name:?} in ${block}")))
    }

    /// Resolve the `ref $block = name [: station ...]` links among `statements` (the body of a `$MODE`
    /// or `$STATION` def, or `$GLOBAL`). A link without station qualifiers applies to every station;
    /// a qualified link applies only to the stations it lists. `station = None` returns all links.
    /// A link to a def that does not exist is an error.
    pub fn resolve<'a>(
        &'a self,
        statements: &'a [Statement],
        block: &str,
        station: Option<&str>,
    ) -> Result<Vec<&'a Def>> {
        let key = format!("ref ${block}");
        all(statements, &key)
            .filter(|s| station.is_none_or(|st| s.fields.len() <= 1 || s.fields[1..].iter().any(|q| q == st)))
            .map(|s| {
                let name =
                    s.fields.first().ok_or_else(|| Error::parse("VEX", format!("line {}: empty {key}", s.line)))?;
                self.def(block, name)
            })
            .collect()
    }
}

/// Strip comments and cut the text into `;`-terminated statements (whitespace collapsed),
/// each with the line it starts on.
fn split_statements(text: &str) -> Result<Vec<(usize, String)>> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let (mut line, mut start_line) = (1, 1);
    let (mut in_quote, mut in_comment, mut escaped) = (false, false, false);
    // byte offset where normal lexing resumes after a literal block or its delimiter
    let mut resume = 0;
    for (i, c) in text.char_indices() {
        if c == '\n' {
            line += 1;
            in_comment = false;
        }
        if in_comment || i < resume {
            continue;
        }
        if in_quote {
            cur.push(c);
            in_quote = c != '"' || escaped;
            escaped = c == '\\' && !escaped;
            continue;
        }
        match c {
            // VEX 1.5 permits all characters except ')', NUL and newline in a delimiter.
            '(' if cur == "start_literal" || cur == "end_literal" => {
                let n = text[i..]
                    .find([')', '\n', '\r', '\0'])
                    .filter(|&n| text.as_bytes()[i + n] == b')')
                    .ok_or_else(|| Error::parse("VEX", format!("line {start_line}: invalid literal delimiter")))?;
                resume = i + n + 1;
                cur.push_str(&text[i..resume]);
            }
            '*' => in_comment = true,
            ';' => {
                let statement = std::mem::take(&mut cur).trim_end().to_string();
                if let Some(string) = statement.strip_prefix("start_literal(").and_then(|s| s.strip_suffix(')')) {
                    resume = literal_end(text, i, string).ok_or_else(|| {
                        let end = format!("no line after it starts with end_literal({string});");
                        Error::parse("VEX", format!("line {start_line}: unterminated literal block: {end}"))
                    })?;
                }
                out.push((start_line, statement));
            }
            c if c.is_whitespace() => {
                // collapse runs of blanks/newlines; drop leading ones
                if !cur.is_empty() && !cur.ends_with(' ') {
                    cur.push(' ');
                }
            }
            c => {
                if cur.is_empty() {
                    start_line = line;
                }
                // a quote opens a string only at the start of a field
                in_quote = c == '"' && matches!(cur.trim_end().chars().last(), None | Some('=' | ':'));
                cur.push(c);
            }
        }
    }
    if in_quote {
        return Err(Error::parse("VEX", format!("line {start_line}: unterminated quoted string")));
    }
    if !cur.trim().is_empty() {
        return Err(Error::parse(
            "VEX",
            format!("line {start_line}: statement without terminating ';': {:?}", cur.trim()),
        ));
    }
    Ok(out)
}

/// Where a literal block opened by the `start_literal(<string>);` that ends at byte `from` is
/// over: the offset of the first later line that starts with `end_literal(<string>)`. The block is
/// the lines in between (VEX 1.5 definition, "Literal Block Construct": the start statement is the
/// last one on its line, the end statement the first one on its line).
fn literal_end(text: &str, from: usize, string: &str) -> Option<usize> {
    let end = format!("end_literal({string})");
    let mut at = from + text[from..].find('\n')? + 1;
    for line in text[at..].split_inclusive('\n') {
        if line.trim_start().strip_prefix(&end).is_some_and(|rest| rest.trim_start().starts_with(';')) {
            return Some(at);
        }
        at += line.len();
    }
    None
}

/// Index of the first `sep` outside quoted strings.
fn find_unquoted(s: &str, sep: char) -> Option<usize> {
    let (mut in_quote, mut escaped, mut field_start) = (false, false, true);
    for (i, c) in s.char_indices() {
        if in_quote {
            in_quote = c != '"' || escaped;
            escaped = c == '\\' && !escaped;
        } else if c == sep {
            return Some(i);
        } else if c == '"' && field_start {
            in_quote = true;
        }
        if !c.is_whitespace() {
            field_start = matches!(c, '=' | ':');
        }
    }
    None
}

fn unquote(field: &str) -> String {
    let f = field.trim();
    match f.strip_prefix('"').and_then(|x| x.strip_suffix('"')) {
        Some(inner) if f.len() >= 2 => inner.replace("\\\"", "\""),
        _ => f.to_string(),
    }
}

fn parse_statement(raw: &str, line: usize) -> Statement {
    if raw.starts_with("start_literal(") || raw.starts_with("end_literal(") {
        return Statement { key: raw.to_string(), fields: Vec::new(), line };
    }
    let Some(eq) = find_unquoted(raw, '=') else {
        return Statement { key: raw.to_string(), fields: Vec::new(), line };
    };
    // "ref $FREQ" and "ref  $FREQ" are the same key
    let key = raw[..eq].split_whitespace().collect::<Vec<_>>().join(" ");
    let mut fields = Vec::new();
    let mut rest = &raw[eq + 1..];
    while let Some(i) = find_unquoted(rest, ':') {
        fields.push(unquote(&rest[..i]));
        rest = &rest[i + 1..];
    }
    fields.push(unquote(rest));
    Statement { key, fields, line }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SAMPLE: &str = r#"VEX_rev = 1.5;
* a comment; with a semicolon
$GLOBAL;
     ref $EXPER = TEST;   * trailing comment
$EXPER;
def TEST;
     exper_description = "two words; and a * star : colon";
     target_correlator = "say \"hi\"";
enddef;
$MODE;
def m1;
     ref $FREQ = fA:On:Mc;
     ref  $FREQ = fB : Wz;
     ref $IF = ifAll;
enddef;
$FREQ;
def fA; chan_def = : 8411.99 MHz : U : 16.00 MHz : &CH01 : &BBC01 : &U_Cal; enddef;
def fB; chan_def = &X : 8412.00 MHz : L : 8.00 MHz : &CH01 : &BBC01 : &U_Cal; enddef;
$IF;
def ifAll; enddef;
$SOURCE;
def S1;
     ra = 22h13m44.8600000s; dec = -11d43'44.100000"; ref_coord_frame = J2000;
     horizon_map_az = 0.0 deg: 10.0:
                      20.0;
enddef;
$SCHED;
scan No0001;
     start=2011y087d08h45m00s; mode=m1; source=S1;
     station=On:    0 sec:  270 sec:    0.000 GB:   :       : 1;
endscan;
"#;

    #[test]
    fn tree() {
        let v = Vex::parse(SAMPLE).unwrap();
        assert_eq!(v.rev, "1.5");
        let names: Vec<_> = v.blocks.iter().map(|b| b.name.as_str()).collect();
        assert_eq!(names, ["GLOBAL", "EXPER", "MODE", "FREQ", "IF", "SOURCE", "SCHED"]);
        assert_eq!(v.block("GLOBAL").unwrap().statements[0].fields, ["TEST"]);
        let exper = v.def("EXPER", "TEST").unwrap();
        assert_eq!(exper.first("exper_description").unwrap().fields, ["two words; and a * star : colon"]);
        assert_eq!(exper.first("target_correlator").unwrap().fields, ["say \"hi\""]);
        // the arc-second mark is not a quote; three statements share one line
        let s1 = v.def("SOURCE", "S1").unwrap();
        assert_eq!(s1.first("dec").unwrap().fields, ["-11d43'44.100000\""]);
        assert_eq!(s1.first("ref_coord_frame").unwrap().fields, ["J2000"]);
        assert_eq!(s1.first("horizon_map_az").unwrap().fields, ["0.0 deg", "10.0", "20.0"]);
        assert_eq!(s1.first("ra").unwrap().line, 23);
        // empty leading field of chan_def is kept
        let ch = v.def("FREQ", "fA").unwrap().first("chan_def").unwrap();
        assert_eq!(ch.fields, ["", "8411.99 MHz", "U", "16.00 MHz", "&CH01", "&BBC01", "&U_Cal"]);
        let scan = &v.block("SCHED").unwrap().defs[0];
        assert!(scan.is_scan);
        assert_eq!(scan.first("station").unwrap().fields, ["On", "0 sec", "270 sec", "0.000 GB", "", "", "1"]);
    }

    #[test]
    fn station_qualified_refs() {
        let v = Vex::parse(SAMPLE).unwrap();
        let mode = &v.def("MODE", "m1").unwrap().statements;
        let name = |st| v.resolve(mode, "FREQ", st).unwrap().iter().map(|d| d.name.clone()).collect::<Vec<_>>();
        assert_eq!(name(Some("On")), ["fA"]);
        assert_eq!(name(Some("Wz")), ["fB"]);
        assert!(name(Some("Zz")).is_empty());
        assert_eq!(name(None), ["fA", "fB"]);
        // unqualified link applies to everybody
        assert_eq!(v.resolve(mode, "IF", Some("Zz")).unwrap()[0].name, "ifAll");
        // dangling link
        let broken = SAMPLE.replace("def fB;", "def fC;");
        let v = Vex::parse(&broken).unwrap();
        assert!(v.resolve(&v.def("MODE", "m1").unwrap().statements, "FREQ", None).is_err());
    }

    /// A literal block may hold anything (VEX 1.5 definition): text that would open a string, a
    /// block or a def is not VEX, and only the line that starts with the same `end_literal` closes it.
    #[test]
    fn literal_blocks_are_skipped() {
        let text = "VEX_rev = 1.5;\n$SCHEDULING_PARAMS;\ndef SKED;\n  start_literal(x); * free text follows\n  \
                    a \"quote; $SITE; def y; enddef;\n  end_literal(); is not the end\n  end_literal(x);\n  \
                    after = 1;\nenddef;\n$SITE;\n";
        let v = Vex::parse(text).unwrap();
        assert_eq!(v.blocks.iter().map(|b| b.name.as_str()).collect::<Vec<_>>(), ["SCHEDULING_PARAMS", "SITE"]);
        let def = v.def("SCHEDULING_PARAMS", "SKED").unwrap();
        let keys: Vec<_> = def.statements.iter().map(|s| (s.key.as_str(), s.line)).collect();
        assert_eq!(keys, [("start_literal(x)", 4), ("end_literal(x)", 7), ("after", 8)]);
        let open = Vex::parse(&text.replace("  end_literal(x);\n", "")).unwrap_err().to_string();
        assert!(open.contains("line 4") && open.contains("end_literal(x)"), "{open}");
        // Inside the delimiter, blanks and VEX metacharacters are ordinary text.
        let tricky = text.replace("(x)", "(a  b=*;\" )").replace("end_literal();", "end_literal(a  b=*;\" )");
        let v = Vex::parse(&tricky).unwrap();
        let stmts = &v.def("SCHEDULING_PARAMS", "SKED").unwrap().statements;
        assert_eq!(stmts[0].key, "start_literal(a  b=*;\" )");
        assert_eq!((stmts[1].key.as_str(), stmts[1].line), ("end_literal(a  b=*;\" )", 7));
        assert_eq!(stmts[2].key, "after");
    }

    #[test]
    fn malformed() {
        for bad in [
            "",
            "$GLOBAL;",                                 // no VEX_rev
            "VEX_rev = 1.5; $A; def x; a = 1;",         // unterminated def
            "VEX_rev = 1.5; $A; def x; def y; enddef;", // nested def
            "VEX_rev = 1.5; $A; enddef;",               // unmatched
            "VEX_rev = 1.5; $A; def x; endscan;",       // mismatched
            "VEX_rev = 1.5; $A; a = \"open;",           // unterminated string
            "VEX_rev = 1.5; $A; a = 1",                 // missing ';'
            "VEX_rev = 1.5; a = 1;",                    // statement outside a block
            "VEX_rev = 1.5; def x; enddef;",            // def outside a block
        ] {
            assert!(Vex::parse(bad).is_err(), "{bad:?} should be rejected");
        }
    }
}
