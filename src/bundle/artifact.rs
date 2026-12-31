//! Parse and hash the same artifact handle. The digest covers the raw stream,
//! including compressed bytes when an artifact uses gzip.
use super::{invalid, regular};
use crate::Result;
use sha2::{Digest, Sha256};
use std::{
    fs::File,
    io::{self, BufRead, BufReader, Read},
    path::Path,
};

pub(super) const MAX_ARTIFACT: u64 = 512 * 1024 * 1024;

pub(super) fn parse<T>(
    path: &Path,
    expected: &str,
    limit: u64,
    parse: impl FnOnce(&mut dyn Read) -> Result<T>,
) -> Result<T> {
    parse_and_hash(path, Some(expected), limit, parse).map(|(value, _)| value)
}

pub(super) fn parse_and_hash<T>(
    path: &Path,
    expected: Option<&str>,
    limit: u64,
    parse: impl FnOnce(&mut dyn Read) -> Result<T>,
) -> Result<(T, [u8; 32])> {
    regular(path, false)?;
    let file = File::open(path)?;
    let metadata = file.metadata()?;
    if !metadata.is_file() || metadata.len() > limit {
        return Err(invalid("invalid or oversized bundle artifact"));
    }
    let initial = metadata.len();
    let mut raw = Checked {
        input: file,
        limit: initial,
        consumed: 0,
        hash: Sha256::new(),
    };
    let result = {
        let mut reader = BufReader::new(&mut raw);
        if reader.fill_buf()?.starts_with(&[0x1f, 0x8b]) {
            let mut decoded = Checked {
                input: flate2::bufread::MultiGzDecoder::new(&mut reader),
                limit,
                consumed: 0,
                hash: NoDigest,
            };
            parse(&mut decoded)
        } else {
            parse(&mut reader)
        }
    };
    // If parsing exits early, still compare the complete raw byte stream.
    // This also gives checksum failures the same precedence as before.
    io::copy(&mut raw, &mut io::sink())?;
    let actual: [u8; 32] = raw.hash.finalize().into();
    let matches = expected.is_none_or(|expected| {
        expected.len() == 2 * actual.len()
            && actual
                .iter()
                .zip(expected.as_bytes().as_chunks::<2>().0)
                .all(|(&byte, pair)| {
                    const HEX: &[u8] = b"0123456789abcdef";
                    *pair == [HEX[(byte >> 4) as usize], HEX[(byte & 15) as usize]]
                })
    });
    if !matches || raw.consumed != initial {
        return Err(invalid(format!(
            "{}: SHA-256 checksum mismatch",
            path.file_name().unwrap_or_default().to_string_lossy()
        )));
    }
    Ok((result?, actual))
}

trait Accumulate {
    fn add(&mut self, bytes: &[u8]);
}

impl Accumulate for Sha256 {
    fn add(&mut self, bytes: &[u8]) {
        self.update(bytes);
    }
}

struct NoDigest;

impl Accumulate for NoDigest {
    fn add(&mut self, _: &[u8]) {}
}

struct Checked<R, D> {
    input: R,
    consumed: u64,
    limit: u64,
    hash: D,
}

impl<R: Read, D: Accumulate> Read for Checked<R, D> {
    fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
        if bytes.is_empty() {
            return Ok(0);
        }
        let count = bytes.len().min((self.limit - self.consumed + 1) as usize);
        let bytes = &mut bytes[..count];
        let actual = self.input.read(bytes)?;
        if actual as u64 > self.limit - self.consumed {
            return Err(io::Error::other("artifact exceeds the admitted length"));
        }
        self.consumed += actual as u64;
        self.hash.add(&bytes[..actual]);
        Ok(actual)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::input;
    use std::{
        path::PathBuf,
        sync::atomic::{AtomicUsize, Ordering},
    };

    struct TestDirectory(PathBuf);

    impl TestDirectory {
        fn new() -> Self {
            static NEXT: AtomicUsize = AtomicUsize::new(0);
            let path = std::env::temp_dir().join(format!(
                "kira-artifact-{}-{}",
                std::process::id(),
                NEXT.fetch_add(1, Ordering::Relaxed)
            ));
            std::fs::create_dir(&path).unwrap();
            Self(path)
        }
    }

    impl Drop for TestDirectory {
        fn drop(&mut self) {
            std::fs::remove_dir_all(&self.0).unwrap();
        }
    }

    #[cfg(unix)]
    #[test]
    fn pathname_replacement_during_parse_cannot_change_verified_bytes() {
        let test = TestDirectory::new();
        let path = test.0.join("original.tsv");
        let replacement = test.0.join("replacement.tsv");
        std::fs::write(&path, b"prefix and suffix").unwrap();
        std::fs::write(&replacement, b"unverified bytes").unwrap();
        let expected = input::digest(&path).unwrap();
        let prefix = parse(&path, &expected, 1024, |source| {
            let mut prefix = [0; 6];
            source.read_exact(&mut prefix)?;
            std::fs::rename(&replacement, &path)?;
            Ok(prefix)
        })
        .unwrap();
        assert_eq!(&prefix, b"prefix");
        assert_ne!(input::digest(&path).unwrap(), expected);
    }

    #[test]
    fn checksum_still_checks_unconsumed_suffix() {
        let test = TestDirectory::new();
        let file = test.0.join("sample.tsv");
        std::fs::write(&file, b"prefix and suffix").unwrap();
        let expected = input::digest(&file).unwrap();
        std::fs::write(&file, b"prefix then other").unwrap();
        let result = parse(&file, &expected, 1024, |source| {
            let mut prefix = [0; 6];
            source.read_exact(&mut prefix)?;
            Ok(prefix)
        });
        assert!(
            result
                .unwrap_err()
                .to_string()
                .contains("SHA-256 checksum mismatch")
        );
    }
}
