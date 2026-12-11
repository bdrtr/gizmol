//! The terminal gizmol was started from, if it was.
//!
//! gizmol is a console program on every system, so that `--image` prints what went wrong and a
//! script waits for it. Windows gives such a program a console window of its own when it is started
//! by a click; [`let_go_of_own`] closes it.

use std::io::IsTerminal;

/// Whether someone at a terminal sees what is printed. Not by a click: then only the window tells.
pub fn is_there() -> bool {
    std::io::stdout().is_terminal() || std::io::stderr().is_terminal()
}

/// Closes the console window Windows opened for gizmol alone; one it was started from stays.
#[cfg(windows)]
#[allow(unsafe_code)]
pub fn let_go_of_own() {
    #[link(name = "kernel32")]
    unsafe extern "system" {
        fn GetConsoleProcessList(processes: *mut u32, room: u32) -> u32;
        fn FreeConsole() -> i32;
    }
    let mut processes = [0; 2];
    // SAFETY: the first is given a buffer and its length, and only writes within it; the second
    // takes nothing. Both are documented to be called at any time.
    unsafe {
        if GetConsoleProcessList(processes.as_mut_ptr(), processes.len() as u32) == 1 {
            FreeConsole();
        }
    }
}

/// Only Windows opens one.
#[cfg(not(windows))]
pub fn let_go_of_own() {}
