//! A film's pictures, coded as H.264 into an MP4 file as they are drawn: what every player, browser and
//! presentation shows.
//!
//! The coding is `rusty_h264-encoder`'s. Every second of the film is coded by itself, on a thread of
//! its own, several at once ([`Video::add`]): it takes longer than the drawing. In a browser it is
//! coded by a worker of the page's, a second at a time (`host::code`), and the film is downloaded once
//! it is whole.

use std::collections::VecDeque;
use std::path::{Path, PathBuf};
use std::time::Duration;

use rusty_h264_common::YuvFrame;
use rusty_h264_encoder::{Encoder, EncoderConfig, Preset};

use crate::host::Pending;
use crate::mp4::Mp4;

/// What a film is written into: a file, under another name until it is whole.
#[cfg(not(target_arch = "wasm32"))]
type Written = std::io::BufWriter<std::fs::File>;
/// In a browser, the page's memory.
#[cfg(target_arch = "wasm32")]
type Written = std::io::Cursor<Vec<u8>>;

/// Pictures a second.
pub const RATE: u32 = 30;

/// How coarse the coding is, 0 to 51. Here a picture is within 2 steps of 255 of what was drawn, in the
/// mean of its pixels, and a second of a protein turning takes half a megabyte to one and a half.
const COARSENESS: u8 = 23;

/// The longest and the shortest side a film has, pixels: the longest every player takes.
pub const SIDES: (u32, u32) = (64, 3840);

/// How many bytes the pictures being coded may take: four seconds' at 1920 × 1080, one's at
/// 3840 × 2160.
const ROOM: usize = 400 << 20;

/// A film being written.
pub struct Video {
    /// Written under another name until it is whole.
    #[cfg(not(target_arch = "wasm32"))]
    part: PathBuf,
    out: PathBuf,
    film: Option<Mp4<Written>>,
    size: (u32, u32),
    /// The pictures of the second being gathered, and those being coded, in their order.
    gathered: Vec<YuvFrame>,
    coding: VecDeque<Pending<Result<Vec<Vec<u8>>, String>>>,
    /// How many are coded at once.
    most: usize,
}

impl Video {
    /// Begins a film at `out` of pictures of `size` ([`fitting`]).
    pub fn begin(out: &Path, size: (u32, u32)) -> Result<Video, String> {
        let said = |e: std::io::Error| format!("{}: {e}", out.display());
        #[cfg(not(target_arch = "wasm32"))]
        let part = out.with_extension(format!("mp4-{}", std::process::id()));
        #[cfg(not(target_arch = "wasm32"))]
        let written = std::io::BufWriter::new(std::fs::File::create(&part).map_err(said)?);
        #[cfg(target_arch = "wasm32")]
        let written = std::io::Cursor::new(Vec::new());
        let film = Mp4::begin(written, (size.0 as u16, size.1 as u16), RATE).map_err(said)?;
        let threads = std::thread::available_parallelism().map_or(1, usize::from);
        let second = RATE as usize * (size.0 as usize * size.1 as usize) * 3 / 2;
        Ok(Video {
            #[cfg(not(target_arch = "wasm32"))]
            part,
            out: out.into(),
            film: Some(film),
            size,
            gathered: Vec::new(),
            coding: VecDeque::new(),
            most: (threads / 2).min(ROOM / second).clamp(1, 4),
        })
    }

    /// Adds a picture: 4 bytes a pixel, red, green, blue and one left out, from the top.
    pub async fn add(&mut self, picture: &[u8]) -> Result<(), String> {
        self.gathered
            .push(in_television_colours(picture, self.size));
        if self.gathered.len() < RATE as usize {
            return Ok(());
        }
        self.code_gathered();
        self.write(self.most).await
    }

    /// Writes the rest, and the film is there; whatever was at its path is not any more. In a
    /// browser, it is downloaded.
    pub async fn finish(mut self) -> Result<(), String> {
        self.code_gathered();
        self.write(0).await?;
        let film = self.film.take().expect("not finished before");
        let said = |e: std::io::Error| format!("{}: {e}", self.out.display());
        let written = film.finish().map_err(said)?;
        // (the file written out and closed before it is renamed, which Windows asks)
        #[cfg(not(target_arch = "wasm32"))]
        return written
            .into_inner()
            .map_err(|e| said(e.into_error()))
            .and_then(|file| {
                drop(file);
                std::fs::rename(&self.part, &self.out).map_err(said)
            });
        #[cfg(target_arch = "wasm32")]
        return crate::host::write(&self.out, written.get_ref());
    }

    /// Starts coding what was gathered.
    fn code_gathered(&mut self) {
        if self.gathered.is_empty() {
            return;
        }
        let pictures = std::mem::take(&mut self.gathered);
        let size = self.size;
        let coding =
            Pending::awaiting(move || async move { crate::host::code(pictures, size).await });
        self.coding.push_back(coding);
    }

    /// Writes what is coded, waiting for it until no more than `left` seconds of it are under way.
    async fn write(&mut self, left: usize) -> Result<(), String> {
        while self.coding.len() > left {
            let coding = self.coding.pop_front().expect("more than some");
            while !coding.is_done() {
                crate::host::pause(Duration::from_millis(2)).await;
            }
            let coded = coding
                .finish()
                .map_err(|_| "its coding stopped".to_string())??;
            let film = self.film.as_mut().expect("not finished yet");
            for picture in coded {
                let added = film.add(&picture);
                added.map_err(|e| format!("{}: {e}", self.out.display()))?;
            }
        }
        Ok(())
    }
}

impl Drop for Video {
    /// One not finished leaves nothing behind.
    fn drop(&mut self) {
        #[cfg(not(target_arch = "wasm32"))]
        if self.film.take().is_some() {
            std::fs::remove_file(&self.part).ok();
        }
    }
}

/// `pictures` of `size`, a second of a film or less, coded as H.264: each picture's units.
pub fn code(pictures: &[YuvFrame], size: (u32, u32)) -> Result<Vec<Vec<u8>>, String> {
    let mut how = EncoderConfig::new(size.0 as usize, size.1 as usize);
    (how.qp, how.bitrate) = (COARSENESS, 0);
    (how.gop_size, how.framerate) = (RATE, RATE as f32);
    how.preset = Preset::Balanced;
    let coder = Encoder::new(how).map_err(|e| e.to_string())?;
    coder.encode_all(pictures).map_err(|e| e.to_string())
}

/// The size of a film's pictures nearest `size`: its sides even, as the coding has a colour for two
/// pixels by two, and neither beyond [`SIDES`].
pub fn fitting(size: (u32, u32)) -> (u32, u32) {
    let (least, most) = SIDES;
    let scale = (most as f32 / size.0.max(size.1).max(1) as f32).min(1.0);
    let side = |side: u32| ((side as f32 * scale / 2.0).round() as u32 * 2).clamp(least, most);
    (side(size.0), side(size.1))
}

/// `picture` as H.264 has it: how light each pixel is, and the colour of each two by two, in high
/// definition television's numbers (BT.709, black at 16 and white at 235).
fn in_television_colours(picture: &[u8], (wide, high): (u32, u32)) -> YuvFrame {
    let (wide, high) = (wide as usize, high as usize);
    const LIGHT: [f32; 3] = [0.2126, 0.7152, 0.0722];
    let light = |c: [f32; 3]| c[0] * LIGHT[0] + c[1] * LIGHT[1] + c[2] * LIGHT[2];
    let at = |x: usize, y: usize| {
        let pixel = &picture[4 * (y * wide + x)..][..3];
        [0, 1, 2].map(|k| f32::from(pixel[k]) / 255.0)
    };
    let mut frame = YuvFrame {
        width: wide,
        height: high,
        y: Vec::with_capacity(wide * high),
        u: Vec::with_capacity(wide * high / 4),
        v: Vec::with_capacity(wide * high / 4),
    };
    for y in 0..high {
        let row = (0..wide).map(|x| (16.0 + 219.0 * light(at(x, y))).round() as u8);
        frame.y.extend(row);
    }
    for y in (0..high).step_by(2) {
        for x in (0..wide).step_by(2) {
            let four = [at(x, y), at(x + 1, y), at(x, y + 1), at(x + 1, y + 1)];
            let mean = [0, 1, 2].map(|k| four.iter().map(|c| c[k]).sum::<f32>() / 4.0);
            let light = light(mean);
            let off = |from: f32, least: f32| {
                let off = (from - light) / (2.0 * (1.0 - least));
                (128.0 + 224.0 * off).round() as u8
            };
            frame.u.push(off(mean[2], LIGHT[2]));
            frame.v.push(off(mean[0], LIGHT[0]));
        }
    }
    frame
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn colours_are_televisions() {
        let of = |r: u8, g: u8, b: u8| {
            let picture: Vec<u8> = std::iter::repeat_n([r, g, b, 255], 4).flatten().collect();
            let frame = in_television_colours(&picture, (2, 2));
            assert_eq!(frame.y, [frame.y[0]; 4]);
            [frame.y[0], frame.u[0], frame.v[0]]
        };
        // As BT.709 has them.
        assert_eq!(of(255, 255, 255), [235, 128, 128]);
        assert_eq!(of(0, 0, 0), [16, 128, 128]);
        assert_eq!(of(255, 0, 0), [63, 102, 240]);
        assert_eq!(of(0, 255, 0), [173, 42, 26]);
        assert_eq!(of(0, 0, 255), [32, 240, 118]);
    }

    #[test]
    fn a_films_sides_are_even_and_none_too_long() {
        assert_eq!(fitting((1920, 1080)), (1920, 1080));
        assert_eq!(fitting((1004, 709)), (1004, 710));
        assert_eq!(fitting((7680, 4320)), (3840, 2160));
        assert_eq!(fitting((2, 5000)), (64, 3840));
    }

    /// The film's pictures, as another program reads them: ffmpeg. Passes without it, saying so.
    #[test]
    fn a_film_is_read_by_others_as_it_was_drawn() {
        let dir = std::env::temp_dir().join(format!("gizmol-video-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("a folder");
        let out = dir.join("film.mp4");
        // A red square over blue, further right in each of 70 pictures.
        let (wide, high) = (130u32, 98u32);
        let drawn = |k: u32| -> Vec<u8> {
            let pixel = |i: u32| {
                let (x, y) = (i % wide, i / wide);
                let inside = (k..k + 40).contains(&x) && (30..70).contains(&y);
                [[20, 40, 200, 255], [220, 30, 30, 255]][usize::from(inside)]
            };
            (0..wide * high).flat_map(pixel).collect()
        };
        let mut video = Video::begin(&out, (wide, high)).expect("begun");
        for k in 0..70 {
            pollster::block_on(video.add(&drawn(k))).expect("added");
        }
        pollster::block_on(video.finish()).expect("finished");
        let left = std::fs::read_dir(&dir).expect("there").count();
        assert_eq!(left, 1, "the film alone");

        let read = std::process::Command::new("ffmpeg")
            .args(["-v", "error", "-i"])
            .arg(&out)
            .args(["-f", "rawvideo", "-pix_fmt", "rgba", "-"])
            .output();
        std::fs::remove_dir_all(&dir).ok();
        let Ok(read) = read else {
            return eprintln!("skipped: there is no ffmpeg here");
        };
        assert!(
            read.stderr.is_empty(),
            "{}",
            String::from_utf8_lossy(&read.stderr)
        );
        let one = (4 * wide * high) as usize;
        assert_eq!(read.stdout.len(), 70 * one);
        for (k, picture) in read.stdout.chunks_exact(one).enumerate() {
            let k = k as u32;
            for (x, y) in [(k + 20, 50), (120, 10), (5, 90)] {
                let i = (4 * (y * wide + x)) as usize;
                let (seen, was) = (&picture[i..i + 3], &drawn(k)[i..i + 3]);
                let off = seen.iter().zip(was).map(|(a, b)| a.abs_diff(*b)).max();
                assert!(off <= Some(6), "{k} at {x}, {y}: {seen:?}, drawn {was:?}");
            }
        }
    }

    #[test]
    fn one_given_up_leaves_nothing() {
        let dir = std::env::temp_dir().join(format!("gizmol-given-up-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("a folder");
        let mut video = Video::begin(&dir.join("film.mp4"), (64, 64)).expect("begun");
        pollster::block_on(video.add(&[0; 4 * 64 * 64])).expect("added");
        drop(video);
        let left = std::fs::read_dir(&dir).expect("there").count();
        std::fs::remove_dir_all(&dir).ok();
        assert_eq!(left, 0);
    }
}
