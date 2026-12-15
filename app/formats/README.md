# What was written once opens always

Scripts and sessions as each version of their format had them, for the tests to open. From gizmol 1.0 on, a
file that one 1.x wrote opens in every later one and shows the same, and these files are how that is known.

- `commands.gzs`: every command, as it is written. A new one is added as a new line; from 1.0 on none is
  changed or taken away.
- `figure.gzs` and `figure.gizmol`: a script with one of everything, and the session saved of it. Each has
  to make what the other does.
- `session.gizmol`: one with entries of an archive and a simulation's run, which a test compares with what
  it was written of.

A key added to sessions, or one that means something else, is a new version of the format (`VERSION` in
`app/src/session.rs`): the new gizmol reads both, and an earlier one refuses the new by name. The new version
gets a folder of its own here, with files it wrote, and the old folders stay as they are. One more value for a
key there is, as a colouring, is no new version: an earlier gizmol says that it does not know that value, and
opens every file without it.

Until 1.0 the format may still change, and folder 1 with it.
