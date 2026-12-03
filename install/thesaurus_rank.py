#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy"]
# ///
"""Ranks the synonyms of thesaurus/english.txt by counter-fitted and GloVe vectors.

Writes thesaurus/english.ranked.txt, `word syn1 syn2 ...` per line: the
synonyms of each word, most similar first (`rank` over counter-fitted vectors,
then GloVe), without forms of the word, at most `N_SYNONYMS`. Writes
thesaurus/english.forms.txt, `form base` per line: words of spell/en.dic and
the WordNet exception lists whose base has a line in english.ranked.txt. Both
files are sorted by byte order.

Downloaded to $XDG_CACHE_HOME on first run:
- counter-fitted vectors (Mrkšić et al. 2016, https://arxiv.org/abs/1603.00892;
  https://github.com/nmrksic/counter-fitting, Apache-2.0) to counter-fitting/.
- GloVe 6B (https://nlp.stanford.edu/projects/glove/, PDDL) to glove/.
"""

import os
import shutil
import subprocess
import urllib.parse
import urllib.request
import zipfile
from collections.abc import Iterable
from pathlib import Path

import numpy as np

COUNTER_FITTED_URL = (
    "https://raw.githubusercontent.com/nmrksic/counter-fitting/master/"
    "word_vectors/counter-fitted-vectors.txt.zip"
)
COUNTER_FITTED_MEMBER = "counter-fitted-vectors.txt"
GLOVE_URL = "https://downloads.cs.stanford.edu/nlp/data/glove.6B.zip"
GLOVE_MEMBER = "glove.6B.300d.txt"
N_SYNONYMS = 30
SUFFIXES = ("s", "es", "d", "ed", "ing", "ly", "ally", "er", "est", "ness")
DOUBLED_CONSONANTS = frozenset("bcdfghjklmnpqrstvz")


def parse(lines: list[str]) -> list[list[str]]:
    """Word lists of thesaurus lines.

    Args:
        lines: Lines of whitespace-separated words. A first line
            `Thesaurus uses encoding ...` is a header.

    Returns:
        One lowercased word list per non-empty line.

    >>> parse(["Thesaurus uses encoding ISO8859-1", "", "big large Huge"])
    [['big', 'large', 'huge']]
    """
    if lines and lines[0].startswith("Thesaurus uses encoding"):
        lines = lines[1:]
    entries = (line.lower().split() for line in lines)
    return [entry for entry in entries if entry]


def candidates(entries: list[list[str]]) -> dict[str, list[str]]:
    """Words that share an entry with each word.

    Args:
        entries: Word lists.

    Returns:
        For each distinct word, the unique words of the entries that contain
        it, in entry order, without the word itself.

    >>> candidates([["big", "large"], ["great", "big", "grand"]])["big"]
    ['large', 'great', 'grand']
    >>> candidates([["one", "i", "one"]])["one"]
    ['i']
    """
    entry_ids: dict[str, list[int]] = {}
    for i, entry in enumerate(entries):
        for word in dict.fromkeys(entry):
            entry_ids.setdefault(word, []).append(i)
    return {
        word: [
            w for w in dict.fromkeys(w for i in ids for w in entries[i]) if w != word
        ]
        for word, ids in entry_ids.items()
    }


def is_form(a: str, b: str) -> bool:
    """Whether one word is an inflected or derived form of the other.

    One word is the other plus a suffix of `SUFFIXES`, also after a dropped
    final e, a doubled final consonant, or a final y changed to i.

    Args:
        a: A word.
        b: A word.

    Returns:
        True if `a` is a form of `b` or `b` a form of `a`.

    >>> is_form("hilarious", "hilariously"), is_form("shrieking", "shriek")
    (True, True)
    >>> is_form("happy", "happily"), is_form("amuse", "amusing")
    (True, True)
    >>> is_form("run", "running"), is_form("comic", "comically")
    (True, True)
    >>> is_form("act", "action"), is_form("big", "large"), is_form("big", "big")
    (False, False, False)
    """
    if len(a) > len(b):
        a, b = b, a
    if not b.startswith(a[:-1]):
        return False
    stems = {a}
    if a.endswith("e"):
        stems.add(a[:-1])
    if a.endswith("y"):
        stems.add(a[:-1] + "i")
    if a[-1] in DOUBLED_CONSONANTS:
        stems.add(a + a[-1])
    return any(b == stem + suffix for stem in stems for suffix in SUFFIXES)


def rank(word: str, words: list[str], spaces: list[dict[str, np.ndarray]]) -> list[str]:
    """Words sorted by cosine similarity to a word, one vector space after another.

    Cosines of two spaces are not comparable, so each space ranks only the
    words that the spaces before it did not.

    Args:
        word: The word to compare with.
        words: Words to sort.
        spaces: Unit word vectors per vector space, in order of precedence.

    Returns:
        For each space in which `word` has a vector, the not-yet-placed `words`
        with a vector there, most similar first. Then the rest in input order.

    >>> first = {"a": np.array([1.0, 0.0]), "b": np.array([0.0, 1.0]),
    ...          "c": np.array([0.6, 0.8])}
    >>> second = {"a": np.array([1.0, 0.0]), "b": np.array([1.0, 0.0]),
    ...           "d": np.array([0.0, 1.0]), "e": np.array([0.8, 0.6]),
    ...           "y": np.array([1.0, 0.0])}
    >>> rank("a", ["b", "x", "d", "e", "c"], [first, second])
    ['c', 'b', 'e', 'd', 'x']
    >>> rank("y", ["d", "x", "e"], [first, second])
    ['e', 'd', 'x']
    >>> rank("x", ["b", "c"], [first, second])
    ['b', 'c']
    """
    ranked: list[str] = []
    rest = words
    for vectors in spaces:
        target = vectors.get(word)
        if target is None:
            continue
        known = [w for w in rest if w in vectors]
        similarities = (
            np.array([vectors[w] for w in known]).reshape(-1, target.size) @ target
        )
        order = np.argsort(-similarities, kind="stable")
        ranked += [known[i] for i in order]
        rest = [w for w in rest if w not in vectors]
    return ranked + rest


def load_vectors(
    path: Path, member: str, vocabulary: set[str]
) -> dict[str, np.ndarray]:
    """Unit word vectors of the words in a vocabulary, from a zip archive.

    Args:
        path: Zip archive.
        member: Text file in the archive, lines `word v1 v2 ...`.
        vocabulary: Words to keep.

    Returns:
        Vector of each word of `vocabulary` that has a line in `member`,
        scaled to length 1.
    """
    vectors = {}
    with zipfile.ZipFile(path) as archive, archive.open(member) as file:
        for line in file:
            word, _, values = line.decode().partition(" ")
            if word in vocabulary:
                vector = np.array(values.split(), dtype=np.float32)
                vectors[word] = vector / np.linalg.norm(vector)
    return vectors


def base_forms(
    words: list[str], heads: set[str], exceptions: dict[str, str]
) -> dict[str, str]:
    """Base word of each form that is not a head word.

    Args:
        words: Words that may be forms.
        heads: Base words.
        exceptions: Irregular form to base, e.g. `ran` to `run`.

    Returns:
        Form to base: each of `words` that is not a head and is a longer form
        (`is_form`) of a head, the shortest such head, ties broken
        alphabetically. Also each form of `exceptions` that is not a head and
        whose base is a head. An exception replaces a regular base.

    >>> base_forms(["dogs", "dog", "runs", "running", "ran"], {"dog", "run", "runs"},
    ...            {"ran": "run", "went": "go"})
    {'dogs': 'dog', 'running': 'run', 'ran': 'run'}
    """
    forms = {}
    for form in words:
        if form in heads:
            continue
        stems = {form[: -len(suffix)] for suffix in SUFFIXES if form.endswith(suffix)}
        bases = sorted(
            (
                base
                for stem in stems
                for base in (stem, stem + "e", stem[:-1], stem[:-1] + "y")
                if base in heads and len(base) < len(form) and is_form(base, form)
            ),
            key=lambda base: (len(base), base),
        )
        if bases:
            forms[form] = bases[0]
    forms.update(
        (form, base)
        for form, base in exceptions.items()
        if form not in heads and base in heads
    )
    return forms


def read_exceptions(paths: Iterable[Path]) -> dict[str, str]:
    """Irregular forms of WordNet exception lists.

    Args:
        paths: WordNet `*.exc` files, lines `form base1 base2 ...`.

    Returns:
        Form to its first base, from the first file that lists the form.
        Multi-word forms (with `_`) are left out.
    """
    exceptions: dict[str, str] = {}
    for path in paths:
        for line in path.read_text(encoding="latin-1").splitlines():
            form, base, *_ = line.split()
            if "_" not in form + base:
                exceptions.setdefault(form, base)
    return exceptions


def wordnet_dict() -> Path:
    """WordNet's dict directory: brew's, else the Linux package path."""
    if brew := shutil.which("brew"):
        prefix = subprocess.run(
            [brew, "--prefix", "wordnet"], capture_output=True, text=True, check=True
        ).stdout.strip()
        return Path(prefix, "dict")
    return Path("/usr/share/wordnet/dict")


def cached_download(url: str, directory: str) -> Path:
    """A file in the cache, downloaded if missing.

    Args:
        url: URL of the file.
        directory: Subdirectory of $XDG_CACHE_HOME (default ~/.cache).

    Returns:
        $XDG_CACHE_HOME/`directory`/<last path part of `url`>.
    """
    cache = Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache"), directory)
    path = cache / urllib.parse.urlparse(url).path.rpartition("/")[2]
    if not path.exists():
        cache.mkdir(parents=True, exist_ok=True)
        partial = path.with_name(path.name + ".part")
        urllib.request.urlretrieve(url, partial)
        partial.rename(path)
    return path


def write_lines(path: Path, lines: Iterable[list[str]]) -> None:
    """Writes space-joined word lists, sorted by byte order.

    Args:
        path: Output file.
        lines: Word lists, one per output line.
    """
    path.write_text(
        "".join(f"{line}\n" for line in sorted(" ".join(words) for words in lines)),
        encoding="ascii",
    )


def main() -> None:
    """Writes the two files of the module docstring."""
    root = Path(__file__).resolve().parent.parent
    entries = parse(
        (root / "thesaurus/english.txt").read_text(encoding="latin-1").splitlines()
    )
    synonyms = candidates(entries)
    spaces = [
        load_vectors(cached_download(url, directory), member, set(synonyms))
        for url, directory, member in (
            (COUNTER_FITTED_URL, "counter-fitting", COUNTER_FITTED_MEMBER),
            (GLOVE_URL, "glove", GLOVE_MEMBER),
        )
    ]

    ranked = {}
    for word, words in synonyms.items():
        non_forms = [w for w in words if not is_form(word, w)]
        if non_forms:
            ranked[word] = rank(word, non_forms, spaces)[:N_SYNONYMS]
    write_lines(
        root / "thesaurus/english.ranked.txt", ([w, *s] for w, s in ranked.items())
    )

    dictionary = {
        w.lower() for w in (root / "spell/en.dic").read_text(encoding="latin-1").split()
    }
    exceptions = read_exceptions(
        wordnet_dict() / f"{pos}.exc" for pos in ("noun", "verb", "adj", "adv")
    )
    forms = base_forms(list(dictionary), set(ranked), exceptions)
    write_lines(
        root / "thesaurus/english.forms.txt", ([f, b] for f, b in forms.items())
    )


if __name__ == "__main__":
    main()
