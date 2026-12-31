use std::{
    fs::File,
    io::{self, BufRead, BufReader, Read},
    path::Path,
};

use crate::Result;
use flate2::bufread::MultiGzDecoder;
use sha2::{Digest, Sha256};

const MAX_DECOMPRESSED: u64 = 512 * 1024 * 1024;

pub fn reader(path: &Path) -> Result<Box<dyn BufRead>> {
    let source: Box<dyn Read> = if path == Path::new("-") {
        Box::new(io::stdin())
    } else {
        Box::new(File::open(path)?)
    };
    decoded_reader(source)
}

/// Decode an already opened stream, enforcing the same limit as pathname inputs.
pub fn decoded_reader(source: Box<dyn Read>) -> Result<Box<dyn BufRead>> {
    let mut source = BufReader::new(source);
    let body: Box<dyn Read> = if source.fill_buf()?.starts_with(&[0x1f, 0x8b]) {
        Box::new(MultiGzDecoder::new(source))
    } else {
        Box::new(source)
    };
    Ok(Box::new(BufReader::new(Limited {
        body,
        remaining: MAX_DECOMPRESSED,
    })))
}

struct Limited {
    body: Box<dyn Read>,
    remaining: u64,
}

impl Read for Limited {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let max_read = buf.len().min(self.remaining as usize + 1);
        let read = self.body.read(&mut buf[..max_read])?;
        if read as u64 > self.remaining {
            return Err(io::Error::other("decompressed input exceeds 512 MiB"));
        }
        self.remaining -= read as u64;
        Ok(read)
    }
}

pub fn digest(path: &Path) -> Result<String> {
    let mut file = File::open(path)?;
    let mut hash = Sha256::new();
    let mut buffer = [0; 32 * 1024];
    loop {
        let read = file.read(&mut buffer)?;
        if read == 0 {
            break;
        }
        hash.update(&buffer[..read]);
    }
    Ok(hash
        .finalize()
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect())
}
