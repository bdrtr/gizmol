"""gizmol from Python: molecules opened, drawn and measured, without a window.

    import gizmol

    view = gizmol.open("4hhb")
    view.style("cartoon").colour("chain")
    view.draw("ligand", "licorice")
    view.picture("haem.png", "85x60mm")

In a notebook a view at the end of a cell shows itself. Every command of gizmol's scripts is a method,
its `-` written `_`: `view.light("soft")`, `view.polar_contacts("ligand")`; `view.help()` lists them, and
the guide says more: https://github.com/bdrtr/gizmol/blob/main/docs/GUIDE.md#scripts

This module has no molecules in it: it drives the program, `gizmol --pipe`, which comes with it from PyPI. It
is looked for where the environment variable GIZMOL says, where pip put it with this module, on the PATH, and
where macOS keeps applications.
"""

from __future__ import annotations

import base64
import csv
import html
import io
import json
import os
import re
import shutil
import subprocess
import sysconfig
import tempfile
import threading
import weakref
from pathlib import Path
from typing import Any, Iterator, List, NoReturn, Optional, Sequence, Tuple, Union

__all__ = ["Error", "Film", "Picture", "Table", "View", "open", "program"]
__version__ = "0.7.0"

Name = Union[str, "os.PathLike[str]"]

#: How large a view shows itself in a notebook, in its pixels; it is drawn with twice as many.
SHOWN = (640, 480)

# Commands whose first words are names, which go in quotation marks where they have blanks in them.
_NAMED = {"call": 2, "close": 1, "keep": 1, "view": 1}
# The columns of tables that are names, whatever they look like: 1E10 is a structure's, and 1 a chain's.
_NAMES = {"atom", "element", "residue", "chain", "alternate", "structure"}
# What an identifier of an archive can be: with anything else in it, it is a file's name.
_IDENTIFIER = re.compile(r"[A-Za-z0-9_-]+")


class Error(Exception):
    """What could not be done, as gizmol says it."""


def program() -> str:
    """The gizmol that is driven: GIZMOL's, the one pip put with this module, the PATH's, or the application
    of a Mac."""
    named = os.environ.get("GIZMOL")
    if named:
        # (with the .exe that Windows has at its end)
        return shutil.which(named) or named
    # pip puts it where this Python's scripts are, or with --user where the user's are: there even where
    # they are not on the PATH, as in a notebook's kernel.
    called = "gizmol" + (sysconfig.get_config_var("EXE") or "")
    schemes = [sysconfig.get_default_scheme(), sysconfig.get_preferred_scheme("user")]
    installed = [Path(sysconfig.get_path("scripts", scheme)) / called for scheme in schemes]
    bundle = Path("Applications/gizmol.app/Contents/MacOS/gizmol")
    places = [*installed, shutil.which("gizmol"), Path("/") / bundle, Path.home() / bundle]
    for place in places:
        if place and os.path.isfile(place):
            return str(place)
    raise Error(
        "gizmol itself is not found: `pip install gizmol` brings it, and so does a release of "
        "https://github.com/bdrtr/gizmol; have that on the PATH or name it in the environment variable GIZMOL"
    )


def open(*names: Name) -> View:  # noqa: A001 (it is gizmol.open)
    """A view of these files, or entries of an archive such as "4hhb", opened together."""
    view = View()
    try:
        return view.open(*names)
    except BaseException:
        view.quit()
        raise


class View:
    """What a window of gizmol would show, and what can be done to it.

    It is a process of its own, which ends with `quit`, at the end of a `with`, or when nothing has the
    view any more. `files` are given to it as on the command line, options too.
    """

    def __init__(self, *files: Name, program: Optional[str] = None) -> None:
        self._lock = threading.RLock()
        self._words: Optional[List[str]] = None
        # What it says besides, for where it ends before its time. A pipe no one reads would fill.
        self._errors = tempfile.TemporaryFile()
        command = [program or globals()["program"](), *map(os.fspath, files), "--pipe"]
        try:
            self._process = subprocess.Popen(
                command,
                stdin=subprocess.PIPE,
                stdout=subprocess.PIPE,
                stderr=self._errors,
                encoding="utf-8",
                # (or Windows opens a console for it)
                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
            )
        except OSError as why:
            self._errors.close()
            raise Error(f"{command[0]} does not start: {why}") from why
        self._end = weakref.finalize(self, _end, self._process, self._errors)
        #: Which gizmol it is.
        self.version: str = self._answer()["gizmol"]

    # How it is asked.

    def run(self, commands: str) -> Optional[str]:
        """Does `commands`, one to a line as in a script, and gives what was asked for, if anything was.

        The first that cannot be done raises an `Error`, and those after it are not done."""
        answers = []
        for line in commands.splitlines():
            if line.strip():
                answers.append(self._ask(line).get("answer"))
        answers = [answer for answer in answers if answer is not None]
        return "\n".join(answers) if answers else None

    def _ask(self, line: str) -> dict:
        with self._lock:
            if not self._end.alive:
                raise Error("this view has ended: open another")
            try:
                assert self._process.stdin
                self._process.stdin.write(line + "\n")
                self._process.stdin.flush()
            except OSError:
                self._ended()
            reply = self._answer()
        if "error" in reply:
            raise Error(reply["error"])
        return reply

    def _answer(self) -> dict:
        assert self._process.stdout
        try:
            line = self._process.stdout.readline()
        except BaseException:
            # Interrupted, with an answer still to come that would be taken for the next one's.
            self.quit()
            raise
        if not line:
            self._ended()
        return json.loads(line)

    def _ended(self) -> NoReturn:
        """Says why the process is no more."""
        code = self._process.wait()
        self._errors.seek(0)
        said = self._errors.read().decode("utf-8", "replace").strip()
        self._end()
        raise Error(f"gizmol ended ({code}): {said or 'it did not say why'}")

    def __getattr__(self, name: str) -> Any:
        word = name.replace("_", "-")
        if name.startswith("_") or word not in self._commands():
            raise AttributeError(f"gizmol has no command {word!r}: view.help() lists them")

        def command(*takes: Any) -> Any:
            named = _NAMED.get(word, 0)
            words = [_word(take) for take in takes[:named]] + [_said(take) for take in takes[named:]]
            reply = self._ask(" ".join([word, *words]))
            return reply.get("answer", self)

        command.__name__ = name
        command.__doc__ = self.help(word)
        return command

    def _commands(self) -> List[str]:
        if self._words is None:
            lines = (self.run("help") or "").splitlines()
            self._words = sorted({line.split()[0] for line in lines if line.strip()})
        return self._words

    def __dir__(self) -> List[str]:
        return sorted({*super().__dir__(), *(word.replace("-", "_") for word in self._commands())})

    def help(self, word: str = "") -> str:
        """The commands there are, or what `word` takes and does."""
        return self.run(f"help {word}".strip()) or ""

    def quit(self) -> None:
        """Ends it."""
        self._end()

    def __enter__(self) -> View:
        return self

    def __exit__(self, *_: object) -> None:
        self.quit()

    # What has files, values or selections in it, which are said another way in Python.

    def open(self, *names: Name) -> View:
        """Opens files, or entries of an archive such as "4hhb", in place of what there is.

        A trajectory goes after the structure of its atoms: `view.open("md.gro", "md.xtc")`."""
        self._ask(_opened("open", names))
        return self

    def add(self, *names: Name) -> View:
        """The same beside what there is."""
        self._ask(_opened("add", names))
        return self

    def draw(self, selection: str, style: str, colouring: Optional[str] = None) -> View:
        """Draws some of it another way: `view.draw("ligand", "licorice", "chain")`."""
        how = style if colouring is None else f"{style}, {colouring}"
        self._ask(f"draw {_said(selection)} as {_said(how)}")
        return self

    def measure(self, *atoms: str) -> float:
        """What is between atoms in the frame shown: of two their distance in Å, of three an angle and
        of four a dihedral in degrees. It is drawn too: `view.measurement("1 off")` hides it."""
        answer = self._ask(f"measure {_between(atoms)}")["answer"]
        number = re.match(r"-?[\d.]+", answer)
        if not number:
            raise Error(answer)
        return float(number.group())

    def follow(self, *atoms: str) -> Table:
        """The same in every frame of a run."""
        return self._table(f"follow {_between(atoms)}")

    def area(self, selection: str = "all", beside: Optional[str] = None) -> float:
        """The area of it that water can touch in the frame shown, Å², as if there were nothing else but
        what is `beside` it: `area("chain A") + area("chain B") - area("chain A or chain B")` is what
        two chains hide of each other."""
        answer = self._ask(f"area {_bare(selection, beside)}")["answer"]
        return float(answer.split()[0])

    def areas(self, selection: str = "all", beside: Optional[str] = None) -> Table:
        """The same of each of its residues."""
        return self._table(f"areas {_bare(selection, beside)}")

    def follow_area(self, selection: str = "all", beside: Optional[str] = None) -> Table:
        """The same of the whole in every frame of a run."""
        return self._table(f"follow-area {_bare(selection, beside)}")

    def rmsd(self, selection: str = "all") -> Table:
        """How far each frame is from the first, or from the one the run is laid over (`fit`)."""
        return self._table(f"rmsd {_said(selection)}")

    def rmsf(self, selection: str = "all") -> Table:
        """How much each residue moves through a run."""
        return self._table(f"rmsf {_said(selection)}")

    def atoms(self, selection: str = "all") -> Table:
        """Its atoms: their names, and where they are in the frame shown."""
        return self._table(f"atoms {_said(selection)}")

    def _table(self, command: str) -> Table:
        return Table(self._ask(command)["answer"])

    def save(self, path: Name) -> View:
        """Saves what is shown as a session (`.gizmol`), or as the script that makes it again (`.gzs`)."""
        self._ask(f"save {_file(path)}")
        return self

    def write(self, selection: str, path: Name) -> View:
        """Writes its atoms where they are shown, `write("chain A", "a.pdb")`, into a `.pdb` or a `.cif` for
        other programs."""
        self._ask(f"write {selection} into {_file(path)}")
        return self

    def script(self, path: Name) -> View:
        """Does what the script at `path` says."""
        self._ask(f"run {_file(path)}")
        return self

    def picture(
        self,
        path: Optional[Name] = None,
        size: Union[str, Tuple[int, int], None] = None,
        letters: Optional[float] = None,
        transparent: bool = False,
    ) -> Picture:
        """Draws what is shown, into the PNG at `path` if that is given.

        `size` is in pixels, `(1600, 1000)` or "1600x1000", or in print, "85x60mm" or "3.5x2.5in 600dpi";
        `letters` are so many times as large as they would be."""
        options = [_size(size), letters and f"letters {letters}", transparent and "transparent"]
        return Picture(*self._drawn("picture", path, ".png", options))

    def film(
        self,
        path: Optional[Name] = None,
        of: Optional[str] = None,
        seconds: Optional[float] = None,
        size: Union[str, Tuple[int, int], None] = None,
        letters: Optional[float] = None,
    ) -> Film:
        """Draws a film, into the MP4 at `path` if that is given: `of` a full "turn", of the "run", or of
        the "views" kept; left out, of the last of these there is."""
        options = [
            of,
            seconds and f"{seconds} s",
            _size(size),
            letters and f"letters {letters}",
        ]
        return Film(*self._drawn("film", path, ".mp4", options))

    def _drawn(
        self, word: str, path: Optional[Name], ending: str, options: Sequence[Any]
    ) -> Tuple[bytes, Optional[Path]]:
        said = [_said(option) for option in options if option]
        with tempfile.TemporaryDirectory(prefix="gizmol-") as folder:
            into = Path(path) if path is not None else Path(folder) / f"drawn{ending}"
            self._ask(" ".join([word, _file(into), *said]))
            # (the name is as the file is called, which may have had its ending added)
            return into.read_bytes(), into if path is not None else None

    def _repr_png_(self) -> Tuple[bytes, dict]:
        wide, high = SHOWN
        drawn = self.picture(size=(2 * wide, 2 * high))
        return drawn.data, {"width": wide, "height": high}

    def __repr__(self) -> str:
        if not self._end.alive:
            return "<gizmol.View, ended>"
        return f"<gizmol.View>\n{self.run('list')}"


class Picture:
    """A picture drawn: its `data`, a PNG's, and its `path`, where it was given one."""

    def __init__(self, data: bytes, path: Optional[Path] = None) -> None:
        self.data = data
        self.path = path

    def save(self, path: Name) -> None:
        """Writes it into a file."""
        Path(path).write_bytes(self.data)

    def _repr_png_(self) -> bytes:
        return self.data

    def __repr__(self) -> str:
        wide, high = (int.from_bytes(self.data[at : at + 4], "big") for at in (16, 20))
        return f"<{type(self).__module__}.Picture {wide}x{high}>"


class Film:
    """A film drawn: its `data`, an MP4's, and its `path`, where it was given one."""

    def __init__(self, data: bytes, path: Optional[Path] = None) -> None:
        self.data = data
        self.path = path

    save = Picture.save

    def _repr_html_(self) -> str:
        data = base64.b64encode(self.data).decode("ascii")
        return (
            '<video controls loop style="max-width: 100%" '
            f'src="data:video/mp4;base64,{data}"></video>'
        )

    def __repr__(self) -> str:
        return f"<gizmol.Film, {len(self.data) / 1e6:.1f} MB>"


class Table(Sequence):
    """Rows of numbers and names, each a `dict` by column: `table[0]["x"]`. `table["x"]` is a column, and
    `pandas.DataFrame(table)` all of it. `text` has it as CSV."""

    def __init__(self, text: str) -> None:
        self.text = text
        lines = csv.reader(io.StringIO(text))
        #: The columns' names.
        self.columns: List[str] = next(lines, [])
        are_names = [column in _NAMES for column in self.columns]
        self._rows = [
            [cell if is_name else _value(cell) for cell, is_name in zip(row, are_names)]
            for row in lines
        ]

    def __len__(self) -> int:
        return len(self._rows)

    def __getitem__(self, which: Any) -> Any:
        if isinstance(which, str):
            if which not in self.columns:
                raise KeyError(f"{which!r}: the columns are {', '.join(self.columns)}")
            at = self.columns.index(which)
            return [row[at] for row in self._rows]
        if isinstance(which, slice):
            return [dict(zip(self.columns, row)) for row in self._rows[which]]
        return dict(zip(self.columns, self._rows[which]))

    def __iter__(self) -> Iterator[dict]:
        return (dict(zip(self.columns, row)) for row in self._rows)

    def save(self, path: Name) -> None:
        """Writes it into a file, as CSV."""
        Path(path).write_text(self.text + "\n", encoding="utf-8")

    def __repr__(self) -> str:
        return f"<gizmol.Table of {len(self)} rows: {', '.join(self.columns)}>"

    def _repr_html_(self) -> str:
        def row(cells: Sequence[Any], kind: str) -> str:
            shown = ("" if cell is None else html.escape(str(cell)) for cell in cells)
            return "<tr>" + "".join(f"<{kind}>{cell}</{kind}>" for cell in shown) + "</tr>"

        most = 20
        rows = [row(self.columns, "th"), *(row(cells, "td") for cells in self._rows[:most])]
        more = f"<p>… and {len(self) - most} rows more</p>" if len(self) > most else ""
        return f"<table>{''.join(rows)}</table>{more}"


def _end(process: subprocess.Popen, errors: Any) -> None:
    """Ends `process`: at the end of what it reads, or, where it is in the middle of something, at once."""
    for pipe in (process.stdin, process.stdout):
        try:
            if pipe:
                pipe.close()
        except OSError:
            pass
    try:
        process.wait(0.2)
    except subprocess.TimeoutExpired:
        process.kill()
        process.wait()
    errors.close()


def _said(what: Any) -> str:
    """An argument as a command has it."""
    if isinstance(what, bool):
        return "on" if what else "off"
    if isinstance(what, os.PathLike):
        return _file(what)
    if not isinstance(what, (str, int, float)):
        raise TypeError(f"{what!r}: give a command text, a number, True or False")
    said = str(what)
    if "\n" in said or "\r" in said:
        raise ValueError(f"{said!r}: an argument is of one line")
    return said


def _word(name: Any) -> str:
    """A name as a command has it: in quotation marks where it has blanks, or is a `#`, which begins a remark."""
    name = _said(name)
    if name and name != "#" and not re.search(r'[\s"]', name):
        return name
    return '"{}"'.format(name.replace("\\", "\\\\").replace('"', '\\"'))


def _file(path: Name) -> str:
    """A file's whole path, as this folder may be another than the one gizmol was started in."""
    return _word(os.path.abspath(os.path.expanduser(os.fspath(path))))


def _opened(word: str, names: Sequence[Name]) -> str:
    if not names:
        raise TypeError("give a file, or an identifier such as '4hhb'")

    def one(name: Name) -> str:
        is_entry = isinstance(name, str) and _IDENTIFIER.fullmatch(name)
        return _word(name) if is_entry and not os.path.exists(name) else _file(name)

    return " ".join([word, *map(one, names)])


def _between(atoms: Sequence[str]) -> str:
    return " to ".join(map(_said, atoms))


def _bare(selection: str, beside: Optional[str]) -> str:
    of = _said(selection)
    return of if beside is None else f"{of} beside {_said(beside)}"


def _size(size: Union[str, Tuple[int, int], None]) -> Optional[str]:
    return size if size is None or isinstance(size, str) else "{}x{}".format(*size)


def _value(cell: str) -> Union[str, int, float, None]:
    """A cell of a table: a number where it is one, which a residue's, 52A, may not be; None where it is
    empty."""
    if not cell:
        return None
    for kind in (int, float):
        try:
            return kind(cell)
        except ValueError:
            pass
    return cell
