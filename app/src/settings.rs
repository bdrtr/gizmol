//! What someone has set that is of no molecule, kept from one time gizmol is opened to the next: how
//! large what is written in its window is, and how much of it. It is a file of text in the folder the
//! system has for such things (`~/.config`, `~/Library/Application Support`, `%APPDATA%`).

use std::path::PathBuf;

use gizmo::prelude::*;
use gizmo::ui::UiScale;

use crate::widgets;

/// How large what is written can be, per cent of what is usual.
const SIZES: [u32; 10] = [75, 90, 100, 115, 130, 150, 175, 200, 250, 300];

/// What is as large as usual, per cent.
pub const USUAL: u32 = 100;

/// The room a window has to have for a layout, pixels of that: what is written is made no larger than
/// leaves it that, or than is usual.
const ROOM: [f32; 2] = [640.0, 400.0];

/// What is set, and where that is kept: for a window, not a picture or a script.
#[derive(Default)]
struct Settings {
    /// How large what is written is now, if that was said: perhaps for this time alone.
    size: Option<u32>,
    kept: Kept,
    path: Option<PathBuf>,
}

/// What is kept of it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Kept {
    /// How large what is written is, per cent of what is usual.
    size: u32,
    /// Whether the window's corner says only what was asked for last.
    brief: bool,
}

impl Default for Kept {
    fn default() -> Kept {
        Kept {
            size: USUAL,
            brief: false,
        }
    }
}

/// How what is written becomes larger or smaller.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Text {
    /// By a step.
    Larger,
    /// By a step.
    Smaller,
    /// As large as usual.
    Usual,
}

/// How large what is written is to be, read from a command line: per cent of what is usual.
pub fn read_size(text: &str) -> Result<u32, String> {
    let [least, .., most] = SIZES;
    let size = text.trim_end_matches('%').parse().ok();
    let size = size.filter(|size| (least..=most).contains(size));
    size.ok_or_else(|| format!("{text}: give how large in per cent, {least} to {most}"))
}

/// Has what is written in `world`'s window be `size` per cent of what is usual, for this time.
pub fn set(world: &mut World, size: u32) {
    change(world, |settings| settings.size = Some(size));
    fit(world);
}

/// Has all be as it was when a window was last open, but for what is written to be as large as `asked`
/// this time; and has what is changed kept.
pub fn begin(world: &mut World, asked: Option<u32>) {
    let path = dirs::config_dir().map(|folder| folder.join("gizmol").join("settings"));
    let text = path.as_ref().and_then(|p| std::fs::read_to_string(p).ok());
    world.insert_resource(Settings {
        size: asked,
        kept: read(&text.unwrap_or_default()),
        path,
    });
    fit(world);
}

/// Has what is written be as large as is set, as far as the window has [`ROOM`] for that.
pub fn fit(world: &mut World) {
    let size = with(world, |settings| {
        settings.size.unwrap_or(settings.kept.size)
    });
    let size = size.min(most(world)) as f32 / USUAL as f32;
    if widgets::zoom(world) != size {
        world.insert_resource(UiScale::fixed(size));
    }
}

/// The largest there is room for, per cent of what is usual.
fn most(world: &World) -> u32 {
    let usual = widgets::window(world).map(|side| side * widgets::zoom(world));
    let times = (usual[0] / ROOM[0]).min(usual[1] / ROOM[1]);
    ((times * USUAL as f32).round() as u32).max(USUAL)
}

/// Makes what is written larger, smaller, or as large as usual, and says how large it is now.
pub fn resize(world: &mut World, text: Text) -> String {
    let now = (widgets::zoom(world) * USUAL as f32).round() as u32;
    let size = match text {
        Text::Larger => SIZES.into_iter().find(|&size| size > now),
        Text::Smaller => SIZES.into_iter().rev().find(|&size| size < now),
        Text::Usual => Some(USUAL),
    };
    let size = size.unwrap_or(now);
    if size > most(world) {
        return format!("text at {now} %: the window has no room for larger");
    }
    change(world, |settings| {
        (settings.size, settings.kept.size) = (None, size);
    });
    fit(world);
    match keep(world) {
        Err(e) => format!("text at {size} %, until gizmol is closed: {e}"),
        Ok(()) => format!("text at {size} %"),
    }
}

/// Whether the window's corner says only what was asked for last.
pub fn is_brief(world: &World) -> bool {
    with(world, |settings| settings.kept.brief)
}

/// Has it say that alone, or all there is to say of what is shown; why that is not kept, if it is not.
pub fn turn_corner(world: &mut World) -> Option<String> {
    change(world, |settings| settings.kept.brief = !settings.kept.brief);
    let why = keep(world).err()?;
    Some(format!("until gizmol is closed: {why}"))
}

fn with<T>(world: &World, read: impl Fn(&Settings) -> T) -> T {
    match world.get_resource::<Settings>() {
        Some(settings) => read(&settings),
        None => read(&Settings::default()),
    }
}

fn change(world: &mut World, change: impl Fn(&mut Settings)) {
    let mut settings = world.remove_resource::<Settings>().unwrap_or_default();
    change(&mut settings);
    world.insert_resource(settings);
}

/// Writes what is kept into its file, if it has one.
fn keep(world: &World) -> Result<(), String> {
    let (kept, path) = with(world, |settings| (settings.kept, settings.path.clone()));
    let Some(path) = path else {
        return Ok(());
    };
    let why = |e: std::io::Error| format!("{}: {e}", path.display());
    if let Some(folder) = path.parent() {
        std::fs::create_dir_all(folder).map_err(why)?;
    }
    let corner = if kept.brief { "brief" } else { "full" };
    let text = format!("text {}\ncorner {corner}\n", kept.size);
    std::fs::write(&path, text).map_err(why)
}

/// What a file's `text` says is kept: what it does not say, or not as it is written here, is as usual.
fn read(text: &str) -> Kept {
    let lines = text.lines().filter_map(|line| line.split_once(' '));
    let mut kept = Kept::default();
    for (word, value) in lines {
        match word {
            "text" => kept.size = read_size(value.trim()).unwrap_or(USUAL),
            "corner" => kept.brief = value.trim() == "brief",
            _ => {}
        }
    }
    kept
}

#[cfg(test)]
mod tests {
    use gizmo::core::window::WindowInfo;

    use super::*;

    #[test]
    fn what_is_set_is_there_again_and_no_larger_than_there_is_room_for() {
        let folder = std::env::temp_dir().join(format!("gizmol-settings-{}", std::process::id()));
        let path = folder.join("there").join("settings");
        let mut world = World::new();
        let window = |width, height| WindowInfo { width, height };
        world.insert_resource(window(1920.0, 1200.0));
        world.insert_resource(Settings {
            path: Some(path.clone()),
            ..Settings::default()
        });
        let again = || read(&std::fs::read_to_string(&path).expect("it is kept"));
        assert_eq!(resize(&mut world, Text::Larger), "text at 115 %");
        assert_eq!(resize(&mut world, Text::Larger), "text at 130 %");
        assert_eq!(resize(&mut world, Text::Smaller), "text at 115 %");
        assert_eq!(turn_corner(&mut world), None);
        let (size, brief) = (115, true);
        assert_eq!(again(), Kept { size, brief });
        (0..20).for_each(|_| drop(resize(&mut world, Text::Larger)));
        assert_eq!(resize(&mut world, Text::Larger), "text at 300 %");

        // In a smaller window it is smaller, for as long as that is; and never smaller than usual.
        world.insert_resource(window(1280.0, 800.0));
        fit(&mut world);
        assert_eq!(widgets::zoom(&world), 2.0);
        let none = "text at 200 %: the window has no room for larger";
        assert_eq!(resize(&mut world, Text::Larger), none);
        world.insert_resource(window(500.0, 300.0));
        fit(&mut world);
        assert_eq!((widgets::zoom(&world), again().size), (1.0, 300));
        assert_eq!(resize(&mut world, Text::Usual), "text at 100 %");
        assert_eq!(again().size, 100);

        // One for this time alone is not kept, and the step from it is to the next there is.
        set(&mut world, 85);
        assert_eq!((widgets::zoom(&world), again().size), (0.85, 100));
        assert_eq!(resize(&mut world, Text::Smaller), "text at 75 %");
        std::fs::remove_dir_all(&folder).expect("the test's own folder");
    }

    #[test]
    fn a_file_someone_broke_is_as_none() {
        for broken in [
            "",
            "text",
            "text large\n",
            "text 5\n",
            "letters 130\n",
            "corner\n",
        ] {
            assert_eq!(read(broken), Kept::default(), "{broken:?}");
        }
    }
}
