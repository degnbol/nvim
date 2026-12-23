#!/usr/bin/env python3
"""Write the sioyek config options and commands as JSON to stdout.

Sources: the sioyek source of the installed build (config/sioyek/install.sh)
and the sioyek documentation.
"""

import dataclasses
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

SIOYEK_REPO = ("https://github.com/degnbol/sioyek", "dev")
DOCS_REPO = ("https://github.com/ahrm/sioyek-documentation", "main")

# Lines of the config files that are not options (ConfigManager::deserialize_file).
DIRECTIVES = {
    "source": "Read the config file at the path. A path that starts with `.` is relative to this file, `~` is the home directory.",
    "new_command": "`new_command _name shell command`: a command that runs a shell command.",
    "new_macro": "`new_macro _name command1;command2`: a command that runs sioyek commands.",
    "new_js_command": "`new_js_command _name file.js[::function]`: a command that runs JavaScript.",
    "new_async_js_command": "`new_async_js_command _name file.js[::function]`: as `new_js_command`, asynchronous.",
    "keymap": "A key binding, as a line of `keys_user.config`.",
}


@dataclasses.dataclass
class Option:
    """A sioyek config option or config directive."""

    type: str
    """Value type as config.cpp names it (`bool`, `float`, `color3`, `macro`, ...), or `directive`."""
    default: str | None = None
    """Default value in config file spelling."""
    min: str | None = None
    """Lower bound of the value."""
    max: str | None = None
    """Upper bound of the value."""
    doc: str | None = None
    """Markdown documentation."""


@dataclasses.dataclass
class Command:
    """A sioyek command."""

    summary: str
    """Human-readable name."""
    doc: str | None = None
    """Markdown documentation."""
    keys: list[str] = dataclasses.field(default_factory=list)
    """Default key bindings."""


def clone(url: str, branch: str, dest: Path) -> Path:
    """Shallow-clone the branch of a git repository.

    Args:
        url: repository URL.
        branch: branch name.
        dest: directory to clone into, which must not exist.

    Returns:
        dest.
    """
    subprocess.run(["git", "clone", "-q", "--depth", "1", "-b", branch, url, str(dest)], check=True)
    return dest


def cpp_value(initializer: str) -> str:
    """The config file spelling of a C++ initializer of a config variable.

    Args:
        initializer: e.g. `{ 0.97f, 0.97f }`, `L"text"`, `true`.

    Returns:
        e.g. `0.97 0.97`, `text`, `1`.
    """
    s = initializer.strip()
    string = re.fullmatch(r'L?"(.*)"', s)
    if string:
        return string[1]
    s = {"true": "1", "false": "0"}.get(s, s)
    parts = [p.strip() for p in s.strip("{} ").split(",")]
    return " ".join(re.sub(r"(?<=\d)f$", "", p) for p in parts if p)


def cpp_defaults(config_cpp: str) -> dict[str, str]:
    """The default of each config variable that config.cpp defines once.

    Args:
        config_cpp: text of config.cpp.

    Returns:
        Variable name to the config file spelling of its initializer.
    """
    definitions: dict[str, list[str]] = {}
    for var, init in re.findall(r"^[\w:]+\s+([A-Z][A-Z0-9_]*)(?:\[\d*\])?\s*=\s*(.+?);", config_cpp, re.MULTILINE):
        definitions.setdefault(var, []).append(init)
    # A variable defined under `#ifdef` per platform has no single default.
    return {var: cpp_value(inits[0]) for var, inits in definitions.items() if len(inits) == 1}


def options(config_cpp: str) -> dict[str, Option]:
    """The options that ConfigManager registers.

    Args:
        config_cpp: text of config.cpp.

    Returns:
        Option name to option, with the default and range where config.cpp gives them.
    """
    defaults = cpp_defaults(config_cpp)
    result = {}
    pattern = r'add_(\w+)\(L"(\w+)",\s*&?(\w+)(?:,\s*\w+\{\s*([-\d.]+)f?,\s*([-\d.]+)f?\s*\})?'
    for kind, name, var, lo, hi in re.findall(pattern, config_cpp):
        result[name] = Option(kind, defaults.get(var), lo or None, hi or None)
    # Built per letter in a loop.
    for prefix, kind in [("highlight_color_", "color3"), ("search_url_", "string"), ("execute_command_", "string")]:
        for letter in "abcdefghijklmnopqrstuvwxyz":
            result[prefix + letter] = Option(kind)
    return result


def commented_lines(config: str) -> list[tuple[str, str]]:
    """The lines of a sioyek config file and the comment above each.

    Args:
        config: text of a config file, with setting lines and `#` comments.

    Returns:
        Per setting line: the stripped line and the comment block right above it.
    """
    result = []
    comment: list[str] = []
    for line in config.splitlines():
        if line.startswith("#"):
            comment.append(line.lstrip("# ").rstrip())
        elif line.strip():
            result.append((line.strip(), " ".join(comment)))
            comment = []
        else:
            comment = []
    return result


def rst_to_markdown(rst: str) -> str:
    """Convert the reStructuredText markup of the sioyek docs to markdown.

    Args:
        rst: a section body.

    Returns:
        markdown.
    """
    rst = re.sub(r":code:`([^`]*)`", r"`\1`", rst)
    rst = re.sub(r":ref:`([^`<]*?)\s*(?:<[^>]*>)?`", r"\1", rst)
    out: list[str] = []
    in_block = False

    def close_block():
        while out and not out[-1].strip():
            out.pop()
        out.append("```")

    for line in rst.splitlines():
        if in_block and line.strip() and not line.startswith(" "):
            close_block()
            out.append("")
            in_block = False
        if line.startswith(".. code-block::"):
            out.append("```")
            in_block = True
        elif line.startswith(".. "):
            continue
        elif in_block:
            if line.strip() or out[-1] != "```":
                out.append(line[3:])
        else:
            out.append(line)
    if in_block:
        close_block()
    return re.sub(r"\n{3,}", "\n\n", "\n".join(out)).strip()


def rst_sections(rst: str, names: set[str]) -> dict[str, str]:
    """The docs of each name, from sections headed `` :code:`name` ``.

    A heading `` :code:`x_a` to :code:`x_z` `` gives the section to every name of
    `names` that is `x_` and one letter.

    Args:
        rst: text of a docs page.
        names: all option or command names.

    Returns:
        Name to markdown section body.
    """
    lines = rst.splitlines()
    headings = [i for i in range(len(lines) - 1)
                if lines[i].strip() and re.fullmatch(r"([=\-^~])\1{3,}", lines[i + 1].strip())]
    result = {}
    for j, i in enumerate(headings):
        end = headings[j + 1] if j + 1 < len(headings) else len(lines)
        body = rst_to_markdown("\n".join(lines[i + 2:end]))
        if not body:
            continue
        titled = re.findall(r":code:`(\w+)`", lines[i])
        letters = re.fullmatch(r":code:`(\w+_)a` to :code:`\1z`", lines[i].strip())
        if letters:
            titled = [n for n in names if re.fullmatch(re.escape(letters[1]) + "[a-z]", n)]
        for name in titled:
            result.setdefault(name, body)
    return result


def commands(input_cpp: str) -> dict[str, Command]:
    """The commands that CommandManager registers, in builds without SIOYEK_DEVELOPER.

    Args:
        input_cpp: text of input.cpp.

    Returns:
        Command name to command, with its human-readable name as summary.
    """
    classes = {}
    parts = re.split(r"^class\s+(\w+)\b", input_cpp, flags=re.MULTILINE)
    for cls, block in zip(parts[1::2], parts[2::2]):
        cname = re.search(r'cname = "(\w+)"', block)
        if not cname or "developer_only = true" in block:
            continue
        hname = re.search(r'hname = "(.*?)";', block)
        classes[cls] = (cname[1], hname[1] if hname else "")
    result = {}
    for cls, alias in re.findall(r'register_command<(\w+)>\((?:"(\w+)")?\)', input_cpp):
        if cls in classes:
            cname, hname = classes[cls]
            result[alias or cname] = Command(f"Alias for `{cname}`" if alias else hname)
    return result


def main() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        src = clone(*SIOYEK_REPO, Path(tmp) / "sioyek") / "pdf_viewer"
        docs = clone(*DOCS_REPO, Path(tmp) / "docs") / "docs" / "source"
        config_cpp = (src / "config.cpp").read_text()
        input_cpp = (src / "input.cpp").read_text()
        prefs = commented_lines((src / "prefs.config").read_text())
        keys = commented_lines((src / "keys.config").read_text())
        config_rst = (docs / "configuration.rst").read_text()
        commands_rst = (docs / "commands.rst").read_text()

    all_options = options(config_cpp)
    # A later line of a config file overrides an earlier one.
    for line, comment in prefs:
        # sioyek reads the name up to the first whitespace.
        name, value = (line.split(None, 1) + [""])[:2]
        if name in all_options:
            all_options[name].default = value
            all_options[name].doc = comment or all_options[name].doc
    for name, doc in rst_sections(config_rst, set(all_options)).items():
        if name in all_options:
            all_options[name].doc = doc
    for name, doc in DIRECTIVES.items():
        all_options[name] = Option("directive", doc=doc)

    all_commands = commands(input_cpp)
    for line, comment in keys:
        # sioyek reads the keys after the last whitespace. A line of several
        # commands binds the keys to the sequence, not to each command.
        name, key = (line.rsplit(None, 1) + [""])[:2]
        if name in all_commands:
            all_commands[name].keys.append(key)
            all_commands[name].doc = all_commands[name].doc or comment or None
    for name, doc in rst_sections(commands_rst, set(all_commands)).items():
        if name in all_commands:
            all_commands[name].doc = doc

    def fields(record: Option | Command) -> dict[str, object]:
        return {k: v for k, v in dataclasses.asdict(record).items() if v}

    json.dump({
        "options": {name: fields(o) for name, o in sorted(all_options.items())},
        "commands": {name: fields(c) for name, c in sorted(all_commands.items())},
    }, sys.stdout, indent=1, ensure_ascii=False)
    print()


if __name__ == "__main__":
    main()
