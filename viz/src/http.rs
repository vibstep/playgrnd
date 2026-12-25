//! A very small HTTP/1.1 server on the standard library's sockets: GET only, one thread per connection, keep-alive,
//! every response with its length. Enough for one page and its data on a local port; nothing else is promised.
use std::io::{BufRead, BufReader, Write};
use std::net::{TcpListener, TcpStream};
use std::sync::Arc;
use std::time::Duration;

pub struct Request {
    /// the path without the query, e.g. `/frame/12`
    pub path: String,
    query: Vec<(String, String)>,
}

impl Request {
    pub fn q(&self, key: &str) -> Option<&str> {
        self.query.iter().find(|(k, _)| k == key).map(|(_, v)| v.as_str())
    }
    pub fn q_num<T: std::str::FromStr>(&self, key: &str) -> Option<T> {
        self.q(key).and_then(|v| v.parse().ok())
    }
}

pub struct Response {
    pub status: u16,
    pub ctype: &'static str,
    pub body: Vec<u8>,
    /// may the browser keep it (images, data of an ended record)
    pub cache: bool,
}

impl Response {
    pub fn ok(ctype: &'static str, body: Vec<u8>) -> Response {
        Response { status: 200, ctype, body, cache: false }
    }
    pub fn bin(body: Vec<u8>) -> Response {
        Response::ok("application/octet-stream", body)
    }
    pub fn json(s: String) -> Response {
        Response::ok("application/json", s.into_bytes())
    }
    pub fn not_found() -> Response {
        Response { status: 404, ctype: "text/plain", body: b"not found".to_vec(), cache: false }
    }
    pub fn cached(mut self) -> Response {
        self.cache = true;
        self
    }
}

fn unescape(s: &str) -> String {
    let b = s.as_bytes();
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        match b[i] {
            b'%' if i + 2 < b.len() => {
                let h = std::str::from_utf8(&b[i + 1..i + 3]).ok().and_then(|x| u8::from_str_radix(x, 16).ok());
                match h {
                    Some(v) => {
                        out.push(v);
                        i += 3;
                    }
                    None => {
                        out.push(b'%');
                        i += 1;
                    }
                }
            }
            b'+' => {
                out.push(b' ');
                i += 1;
            }
            c => {
                out.push(c);
                i += 1;
            }
        }
    }
    String::from_utf8_lossy(&out).into_owned()
}

fn parse(line: &str) -> Option<Request> {
    let mut it = line.split_ascii_whitespace();
    if it.next()? != "GET" {
        return None;
    }
    let target = it.next()?;
    let (path, qs) = target.split_once('?').unwrap_or((target, ""));
    let query = qs.split('&').filter(|s| !s.is_empty()).map(|kv| {
        let (k, v) = kv.split_once('=').unwrap_or((kv, ""));
        (unescape(k), unescape(v))
    });
    Some(Request { path: unescape(path), query: query.collect() })
}

fn connection(s: TcpStream, handler: &(dyn Fn(&Request) -> Response + Send + Sync)) {
    let _ = s.set_read_timeout(Some(Duration::from_secs(60)));
    let _ = s.set_nodelay(true);
    let Ok(mut out) = s.try_clone() else { return };
    let mut r = BufReader::new(s);
    let mut line = String::new();
    loop {
        line.clear();
        match r.read_line(&mut line) {
            Ok(n) if n > 0 => {}
            _ => return,
        }
        let req = parse(&line);
        // the request's header lines are not needed
        let mut h = String::new();
        loop {
            h.clear();
            match r.read_line(&mut h) {
                Ok(n) if n > 0 => {
                    if h == "\r\n" || h == "\n" {
                        break;
                    }
                }
                _ => return,
            }
        }
        let resp = match &req {
            Some(q) => handler(q),
            None => Response { status: 405, ctype: "text/plain", body: b"GET only".to_vec(), cache: false },
        };
        let reason = match resp.status {
            200 => "OK",
            404 => "Not Found",
            405 => "Method Not Allowed",
            _ => "Error",
        };
        let head = format!(
            "HTTP/1.1 {} {}\r\nContent-Type: {}\r\nContent-Length: {}\r\nCache-Control: {}\r\nConnection: keep-alive\r\n\r\n",
            resp.status,
            reason,
            resp.ctype,
            resp.body.len(),
            if resp.cache { "max-age=3600" } else { "no-store" }
        );
        if out.write_all(head.as_bytes()).is_err() || out.write_all(&resp.body).is_err() || out.flush().is_err() {
            return;
        }
    }
}

/// Serves until the process ends.
pub fn serve(listener: TcpListener, handler: Arc<dyn Fn(&Request) -> Response + Send + Sync>) {
    for s in listener.incoming() {
        let Ok(s) = s else { continue };
        let h = handler.clone();
        let _ = std::thread::Builder::new().name("http".into()).spawn(move || connection(s, &*h));
    }
}

/// a JSON string literal
pub fn js(s: &str) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    o.push('"');
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '\n' => o.push_str("\\n"),
            '\r' => o.push_str("\\r"),
            '\t' => o.push_str("\\t"),
            c if (c as u32) < 0x20 => o.push_str(&format!("\\u{:04x}", c as u32)),
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn request_line() {
        let r = parse("GET /frame/12?a=1&b=x%20y+z HTTP/1.1\r\n").unwrap();
        assert_eq!(r.path, "/frame/12");
        assert_eq!(r.q_num::<i32>("a"), Some(1));
        assert_eq!(r.q("b"), Some("x y z"));
        assert!(parse("POST / HTTP/1.1").is_none());
        assert_eq!(unescape("100%"), "100%");
        assert_eq!(js("a\"b\n"), "\"a\\\"b\\n\"");
    }
}
