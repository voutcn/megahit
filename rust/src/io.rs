use std::fs::File;
use std::io::{self, BufRead, BufReader, Cursor, Read};
use std::path::Path;
use std::process::{Child, Command, Stdio};
use std::thread::JoinHandle;

struct Compressor {
    child: Child,
    feeder: JoinHandle<io::Result<()>>,
    program: &'static str,
}

pub struct Input {
    reader: Box<dyn BufRead>,
    compressor: Option<Compressor>,
}

impl Input {
    pub fn stdin() -> Result<Self, String> {
        Self::new(io::stdin())
    }

    pub fn file(path: impl AsRef<Path>) -> Result<Self, String> {
        let path = path.as_ref();
        if path == Path::new("-") {
            return Self::stdin();
        }
        Self::new(File::open(path).map_err(|error| error.to_string())?)
    }

    fn new<R: Read + Send + 'static>(mut source: R) -> Result<Self, String> {
        let mut prefix = vec![0; 3];
        let mut prefix_len = 0;
        while prefix_len < prefix.len() {
            match source.read(&mut prefix[prefix_len..]) {
                Ok(0) => break,
                Ok(read) => prefix_len += read,
                Err(error) if error.kind() == io::ErrorKind::Interrupted => continue,
                Err(error) => return Err(error.to_string()),
            }
        }
        prefix.truncate(prefix_len);
        let program = if prefix.starts_with(b"\x1f\x8b") {
            Some("gzip")
        } else if prefix.starts_with(b"BZh") {
            Some("bzip2")
        } else {
            None
        };
        let mut source = BufReader::new(Cursor::new(prefix).chain(source));

        let Some(program) = program else {
            return Ok(Self {
                reader: Box::new(source),
                compressor: None,
            });
        };
        let mut child = Command::new(program)
            .arg("-dc")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .map_err(|error| format!("failed to start {program}: {error}"))?;
        let mut child_stdin = child
            .stdin
            .take()
            .ok_or_else(|| format!("failed to open {program} input"))?;
        let child_stdout = child
            .stdout
            .take()
            .ok_or_else(|| format!("failed to open {program} output"))?;
        let feeder = std::thread::Builder::new()
            .spawn(move || {
                io::copy(&mut source, &mut child_stdin)?;
                Ok(())
            })
            .map_err(|error| error.to_string())?;

        Ok(Self {
            reader: Box::new(BufReader::new(child_stdout)),
            compressor: Some(Compressor {
                child,
                feeder,
                program,
            }),
        })
    }

    pub fn reader(&mut self) -> &mut dyn BufRead {
        &mut *self.reader
    }

    pub fn finish(self) -> Result<(), String> {
        let Self { reader, compressor } = self;
        drop(reader);
        let Some(Compressor {
            mut child,
            feeder,
            program,
        }) = compressor
        else {
            return Ok(());
        };
        let status = child.wait().map_err(|error| error.to_string())?;
        let feeding = feeder
            .join()
            .map_err(|_| format!("{program} input thread panicked"))?
            .map_err(|error| format!("{program} input failed: {error}"));
        if !status.success() {
            return Err(format!("{program} decompression failed with {status}"));
        }
        feeding
    }
}

pub fn finish_input<T>(input: Input, result: Result<T, String>) -> Result<T, String> {
    input.finish().and(result)
}
