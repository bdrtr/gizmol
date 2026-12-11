//! The MP4 file a film is in: H.264 pictures one after another, then what says where each is and how
//! long it is shown (ISO/IEC 14496-12, -14 and -15).
//!
//! The pictures are written as they come, so a long film takes no memory, and the index after them.

use std::io::{self, Seek, SeekFrom, Write};

/// What a second is divided into: every usual rate of pictures is a whole number of these.
const SECOND: u32 = 90_000;

/// A film being written into `to`.
pub struct Mp4<W: Write + Seek> {
    to: W,
    size: (u16, u16),
    /// How long each picture is shown, of a [`SECOND`].
    shown: u32,
    /// How far it is written.
    at: u64,
    /// The bytes of each picture.
    lengths: Vec<u32>,
    /// Which can be gone to without those before, from 1.
    whole: Vec<u32>,
    /// What every picture is read with: the sequence's parameters, and the pictures'.
    parameters: Option<(Vec<u8>, Vec<u8>)>,
}

/// Where the pictures' box begins, after the file's own; what is written before its content.
const FILE: usize = 32;
const PICTURES: usize = 16;

impl<W: Write + Seek> Mp4<W> {
    /// Begins a film of pictures of this `size`, `rate` a second.
    pub fn begin(mut to: W, size: (u16, u16), rate: u32) -> io::Result<Mp4<W>> {
        let file = boxed(b"ftyp", |b| {
            b.extend(b"isom");
            b.extend(512u32.to_be_bytes());
            b.extend(b"isomiso2avc1mp41");
        });
        debug_assert_eq!(file.len(), FILE);
        to.write_all(&file)?;
        // (its length, in 64 bits, is written once it is known)
        to.write_all(&1u32.to_be_bytes())?;
        to.write_all(b"mdat")?;
        to.write_all(&0u64.to_be_bytes())?;
        Ok(Mp4 {
            to,
            size,
            shown: SECOND / rate,
            at: (FILE + PICTURES) as u64,
            lengths: Vec::new(),
            whole: Vec::new(),
            parameters: None,
        })
    }

    /// Adds the next picture, as its encoder gives it: units after start codes (Annex B).
    pub fn add(&mut self, picture: &[u8]) -> io::Result<()> {
        let mut length = 0;
        let (mut sequence, mut pictures) = (None, None);
        for unit in units(picture) {
            match unit[0] & 0x1f {
                7 => sequence = Some(unit),
                8 => pictures = Some(unit),
                kind => {
                    if kind == 5 {
                        self.whole.push(self.lengths.len() as u32 + 1);
                    }
                    self.to.write_all(&(unit.len() as u32).to_be_bytes())?;
                    self.to.write_all(unit)?;
                    length += 4 + unit.len() as u32;
                }
            }
        }
        if let (None, Some((s, p))) = (&self.parameters, sequence.zip(pictures)) {
            self.parameters = Some((s.to_vec(), p.to_vec()));
        }
        self.whole.dedup();
        self.lengths.push(length);
        self.at += u64::from(length);
        Ok(())
    }

    /// Writes the index, and gives back what it was written into.
    pub fn finish(mut self) -> io::Result<W> {
        let Some(parameters) = self.parameters.take() else {
            return Err(io::Error::other("a film of no pictures"));
        };
        let index = self.index(&parameters);
        self.to.write_all(&index)?;
        self.to.seek(SeekFrom::Start(FILE as u64 + 8))?;
        let length = self.at - FILE as u64;
        self.to.write_all(&length.to_be_bytes())?;
        self.to.flush()?;
        Ok(self.to)
    }

    fn index(&self, (sequence, pictures): &(Vec<u8>, Vec<u8>)) -> Vec<u8> {
        let count = self.lengths.len() as u32;
        // (in 32 bits that is up to 13 hours)
        let lasts = count * self.shown;
        let thousandths = (u64::from(lasts) * 1000 / u64::from(SECOND)) as u32;
        let (wide, high) = self.size;
        // No turning: 1 as 16.16, and as 2.30 in the corner.
        let matrix = |b: &mut Vec<u8>| {
            for k in [0x1_0000u32, 0, 0, 0, 0x1_0000, 0, 0, 0, 0x4000_0000] {
                b.extend(k.to_be_bytes());
            }
        };
        let numbers = |b: &mut Vec<u8>, numbers: &[u32]| {
            numbers.iter().for_each(|n| b.extend(n.to_be_bytes()));
        };
        let header = boxed(b"mvhd", |b| {
            numbers(b, &[0, 0, 0, 1000, thousandths, 0x1_0000]);
            b.extend([1, 0]); // as loud as it is
            b.extend([0; 10]);
            matrix(b);
            b.extend([0; 24]);
            numbers(b, &[2]); // the next track's number
        });
        let track = boxed(b"tkhd", |b| {
            // (there, in the film and in what is shown of it)
            numbers(b, &[3, 0, 0, 1, 0, thousandths, 0, 0, 0, 0]);
            matrix(b);
            numbers(b, &[u32::from(wide) << 16, u32::from(high) << 16]);
        });
        let times = boxed(b"mdhd", |b| {
            numbers(b, &[0, 0, 0, SECOND, lasts]);
            b.extend([0x55, 0xc4, 0, 0]); // of no language
        });
        let handler = boxed(b"hdlr", |b| {
            numbers(b, &[0, 0]);
            b.extend(b"vide");
            b.extend([0; 12]);
            b.extend(b"gizmol\0");
        });
        let coded = boxed(b"avc1", |b| {
            b.extend([0, 0, 0, 0, 0, 0, 0, 1]); // of the data here
            b.extend([0; 16]);
            b.extend(wide.to_be_bytes());
            b.extend(high.to_be_bytes());
            numbers(b, &[0x48_0000, 0x48_0000, 0]); // 72 dots an inch, as is usual
            b.extend([0, 1]); // a picture at a time
            b.extend([0; 32]);
            b.extend([0, 24, 0xff, 0xff]); // 24 bits a pixel, and no palette
            b.extend(boxed(b"avcC", |b| {
                b.extend([1, sequence[1], sequence[2], sequence[3]]);
                b.push(0xff); // a unit's length is in 4 bytes
                b.push(0xe1); // one of these
                b.extend((sequence.len() as u16).to_be_bytes());
                b.extend(sequence);
                b.push(1);
                b.extend((pictures.len() as u16).to_be_bytes());
                b.extend(pictures);
                if matches!(sequence[1], 100 | 110 | 122 | 144) {
                    b.extend([0xfd, 0xf8, 0xf8, 0]); // 4:2:0, in 8 bits
                }
            }));
            // How its numbers are colours: as high definition television has them, black at 16 and
            // white at 235 (BT.709).
            b.extend(boxed(b"colr", |b| {
                b.extend(b"nclx");
                b.extend([0, 1, 0, 1, 0, 1, 0]);
            }));
        });
        let table = boxed(b"stbl", |b| {
            b.extend(boxed(b"stsd", |b| {
                numbers(b, &[0, 1]);
                b.extend(&coded);
            }));
            b.extend(boxed(b"stts", |b| numbers(b, &[0, 1, count, self.shown])));
            b.extend(boxed(b"stss", |b| {
                numbers(b, &[0, self.whole.len() as u32]);
                numbers(b, &self.whole);
            }));
            // All in one piece, which begins after the two boxes' heads.
            b.extend(boxed(b"stsc", |b| numbers(b, &[0, 1, 1, count, 1])));
            b.extend(boxed(b"stsz", |b| {
                numbers(b, &[0, 0, count]);
                numbers(b, &self.lengths);
            }));
            let begins = (FILE + PICTURES) as u32;
            b.extend(boxed(b"stco", |b| numbers(b, &[0, 1, begins])));
        });
        let media = boxed(b"minf", |b| {
            b.extend(boxed(b"vmhd", |b| numbers(b, &[1, 0, 0])));
            b.extend(boxed(b"dinf", |b| {
                b.extend(boxed(b"dref", |b| {
                    numbers(b, &[0, 1]);
                    b.extend(boxed(b"url ", |b| numbers(b, &[1]))); // in this file
                }));
            }));
            b.extend(table);
        });
        boxed(b"moov", |b| {
            b.extend(header);
            b.extend(boxed(b"trak", |b| {
                b.extend(track);
                b.extend(boxed(b"mdia", |b| {
                    b.extend(times);
                    b.extend(handler);
                    b.extend(media);
                }));
            }));
        })
    }
}

/// A box called `name` of what `fill` writes.
fn boxed(name: &[u8; 4], fill: impl FnOnce(&mut Vec<u8>)) -> Vec<u8> {
    let mut bytes = vec![0; 4];
    bytes.extend(name);
    fill(&mut bytes);
    let length = bytes.len() as u32;
    bytes[..4].copy_from_slice(&length.to_be_bytes());
    bytes
}

/// The units in `picture`: what is between its start codes, `00 00 01`, without the zeros before one.
fn units(picture: &[u8]) -> impl Iterator<Item = &[u8]> {
    let mut codes = Vec::new();
    let mut at = 0;
    while let Some(found) = picture[at..].windows(3).position(|w| w == [0, 0, 1]) {
        codes.push(at + found);
        at += found + 3;
    }
    let ends = codes.clone().into_iter().skip(1).chain([picture.len()]);
    let units = codes.into_iter().zip(ends).map(|(code, end)| {
        let unit = &picture[code + 3..end];
        // (the last byte of a unit is never 0)
        let last = unit.iter().rposition(|&b| b != 0);
        &unit[..last.map_or(0, |last| last + 1)]
    });
    units.filter(|unit| !unit.is_empty())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    /// The boxes of `bytes`: each one's name, where it begins, and what is in it.
    fn boxes(bytes: &[u8]) -> Vec<(String, usize, &[u8])> {
        let (mut all, mut at) = (Vec::new(), 0);
        while at < bytes.len() {
            let number = |from: usize, n: usize| {
                let bytes = &bytes[at + from..at + from + n];
                bytes.iter().fold(0, |sum, &b| sum << 8 | usize::from(b))
            };
            let (head, length) = match number(0, 4) {
                1 => (16, number(8, 8)),
                length => (8, length),
            };
            let name = String::from_utf8_lossy(&bytes[at + 4..at + 8]).into_owned();
            all.push((name, at, &bytes[at + head..at + length]));
            at += length;
        }
        all
    }

    fn inside<'a>(bytes: &'a [u8], path: &[&str]) -> &'a [u8] {
        path.iter().fold(bytes, |bytes, name| {
            let found = boxes(bytes).into_iter().find(|(of, ..)| of == name);
            found.unwrap_or_else(|| panic!("no {name}")).2
        })
    }

    #[test]
    fn units_are_what_is_between_the_start_codes() {
        let picture = [
            0, 0, 0, 1, 0x67, 7, 0, 0, 1, 0x68, 0, 0, 3, 0, 0, 1, 0x65, 9,
        ];
        let found: Vec<&[u8]> = units(&picture).collect();
        assert_eq!(found, [&[0x67, 7][..], &[0x68, 0, 0, 3], &[0x65, 9]]);
        assert_eq!(units(&[]).count(), 0);
    }

    #[test]
    fn every_picture_is_where_the_index_says_and_lasts_as_long() {
        let parameters = [0, 0, 1, 0x67, 100, 0, 31, 0, 0, 1, 0x68, 5];
        let mut film = Mp4::begin(Cursor::new(Vec::new()), (640, 360), 30).expect("begun");
        for k in 0..5u8 {
            let mut picture = Vec::new();
            if k % 3 == 0 {
                picture.extend(parameters);
            }
            let kind = if k % 3 == 0 { 0x65 } else { 0x41 };
            picture.extend([0, 0, 0, 1, kind]);
            picture.extend(vec![k + 1; usize::from(k) + 1]);
            film.add(&picture).expect("added");
        }
        let bytes = film.finish().expect("finished").into_inner();
        let all = boxes(&bytes);
        let names: Vec<&str> = all.iter().map(|(name, ..)| name.as_str()).collect();
        assert_eq!(names, ["ftyp", "mdat", "moov"]);
        let table = inside(&bytes, &["moov", "trak", "mdia", "minf", "stbl"]);
        let numbers = |name: &str| -> Vec<u32> {
            let (fours, _) = inside(table, &[name]).as_chunks();
            fours.iter().map(|four| u32::from_be_bytes(*four)).collect()
        };
        assert_eq!(numbers("stts"), [0, 1, 5, 3000]);
        assert_eq!(numbers("stss"), [0, 2, 1, 4]);
        let lengths = numbers("stsz")[3..].to_vec();
        let mut at = numbers("stco")[2] as usize;
        for (k, length) in lengths.into_iter().enumerate() {
            let picture = &bytes[at..at + length as usize];
            let unit = u32::from_be_bytes(picture[..4].try_into().expect("four")) as usize;
            assert_eq!(unit + 4, picture.len());
            assert_eq!(picture[5..], vec![k as u8 + 1; k + 1][..]);
            at += length as usize;
        }
        assert_eq!(
            at, all[2].1,
            "nothing is between the pictures and the index"
        );
        // The parameters are in the index, and not among the pictures.
        let coded = &inside(table, &["stsd"])[8..];
        let coded = inside(coded, &["avc1"]);
        let read_with = inside(&coded[78..], &["avcC"]);
        assert_eq!(read_with[..4], [1, 100, 0, 31]);
        assert_eq!(read_with[6..8], [0, 4]);
        assert_eq!(read_with[8..12], [0x67, 100, 0, 31]);
    }

    #[test]
    fn a_film_of_nothing_is_none() {
        let film = Mp4::begin(Cursor::new(Vec::new()), (64, 64), 30).expect("begun");
        assert!(film.finish().is_err());
    }
}
