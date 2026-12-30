//! Auxiliary annotations and count tables use the same text limits as SCIO.
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

use flate2::bufread::MultiGzDecoder;
use kira_scio::ReadLimits;

use crate::input::error::InputError;

pub(crate) fn lines(path: &Path) -> Result<impl Iterator<Item = io::Result<String>>, InputError> {
    let mut file = BufReader::new(File::open(path).map_err(|e| InputError::io(path, e))?);
    let gzip = file
        .fill_buf()
        .map_err(|e| InputError::io(path, e))?
        .starts_with(&[0x1f, 0x8b]);
    let reader: Box<dyn BufRead> = if gzip || path.extension().is_some_and(|e| e == "gz") {
        Box::new(BufReader::new(MultiGzDecoder::new(file)))
    } else {
        Box::new(file)
    };
    Ok(limited_lines(reader, ReadLimits::default()))
}

fn limited_lines(
    mut reader: impl BufRead,
    limits: ReadLimits,
) -> impl Iterator<Item = io::Result<String>> {
    let mut remaining = limits.max_text_bytes;
    let mut finished = false;
    std::iter::from_fn(move || {
        if finished {
            return None;
        }
        finished = true;
        let limit = remaining.min(limits.max_line_bytes as u64);
        let mut line = String::new();
        match reader.by_ref().take(limit + 1).read_line(&mut line) {
            Ok(0) => None,
            Ok(n) if n as u64 > limit => Some(Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "auxiliary table exceeds the decoded line or file limit",
            ))),
            Ok(n) => {
                remaining -= n as u64;
                finished = false;
                if line.ends_with('\n') {
                    line.pop();
                    if line.ends_with('\r') {
                        line.pop();
                    }
                }
                Some(Ok(line))
            }
            Err(err) => Some(Err(err)),
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn limits_reject_partial_records_instead_of_truncating() {
        let limits = ReadLimits {
            max_line_bytes: 3,
            max_text_bytes: 5,
            ..ReadLimits::default()
        };
        for bytes in ["abc\n", "a\nb\nc\n"] {
            assert!(
                limited_lines(bytes.as_bytes(), limits)
                    .collect::<io::Result<Vec<_>>>()
                    .is_err()
            );
        }
        assert_eq!(
            limited_lines(b"a\r\nbb".as_slice(), limits)
                .collect::<io::Result<Vec<_>>>()
                .unwrap(),
            ["a", "bb"]
        );
    }
}
