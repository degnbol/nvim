#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = ["wn>=1.1,<2"]
# ///
"""Open English WordNet (https://en-word.net/) on the command line.

The lexicon is stored by the `wn` library in $WN_DATA_DIR, else
$XDG_DATA_HOME/wn (default ~/.local/share/wn). Only `download` adds it. After
a major `wn` upgrade changes the database schema, delete that directory and
run `download` again.
"""

import argparse
import os
from pathlib import Path

import wn
import wn.morphy

LEXICON = "oewn:2025+"
POS_NAMES = {"n": "noun", "v": "verb", "a": "adjective", "s": "adjective", "r": "adverb"}


def lexicon() -> wn.Wordnet:
    """The `LEXICON` wordnet, with Morphy to look up inflected forms.

    Returns:
        A Wordnet whose queries also find the base of a regular form (`dogs`).

    Raises:
        wn.Error: The lexicon is not downloaded.
    """
    return wn.Wordnet(LEXICON, lemmatizer=wn.morphy.Morphy())


def overview(words: list[wn.Word]) -> str:
    """The senses of words, as text.

    Args:
        words: Words, in output order.

    Returns:
        Per word, a heading `<part of speech> <lemma>` and its numbered senses
        `lemmas -- (definition; "example")`. Words are separated by a blank line.
    """
    blocks = []
    for word in words:
        lines = [f"{POS_NAMES[word.pos]} {word.lemma()}"]
        for i, synset in enumerate(word.synsets(), 1):
            gloss = "; ".join(
                [synset.definition() or "", *(f'"{e}"' for e in synset.examples())]
            )
            lines.append(f"{i}. {', '.join(synset.lemmas())} -- ({gloss})")
        blocks.append("\n".join(lines))
    return "\n\n".join(blocks)


def attribution(lexicon: wn.Lexicon) -> str:
    """The attribution of an Open English WordNet lexicon.

    Args:
        lexicon: An OEWN lexicon; its metadata has no citation, so the
            canonical one of https://en-word.net/ is added.

    Returns:
        Label, version, URL, license and citation, one block of lines.
    """
    return f"""\
{lexicon.label} {lexicon.version}
{lexicon.url}
License: {lexicon.license}

John P. McCrae, Alexandre Rademaker, Francis Bond, Ewa Rudnicka and Christiane
Fellbaum (2019) English WordNet 2019 – An Open-Source WordNet for English. In
Proceedings of the 10th Global WordNet Conference – GWC 2019, Wrocław.
https://aclanthology.org/2019.gwc-1.31/
"""


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("download", help="add the lexicon unless it is there")
    define = commands.add_parser(
        "define",
        help="senses of a word, or nothing if the word or the lexicon is missing",
    )
    define.add_argument("word")
    commands.add_parser("lemmas", help="each lemma once")
    commands.add_parser("forms", help="`form<TAB>lemma` per irregular form, nouns first")
    commands.add_parser("license", help="attribution of the lexicon")
    args = parser.parse_args()

    # wn reads WN_DATA_DIR itself.
    if "WN_DATA_DIR" not in os.environ:
        data_home = os.environ.get("XDG_DATA_HOME", Path.home() / ".local/share")
        wn.config.data_directory = Path(data_home, "wn")

    match args.command:
        case "download":
            if not wn.lexicons(lexicon=LEXICON):
                wn.download(LEXICON)
        case "define":
            if not wn.lexicons(lexicon=LEXICON):
                return
            words = lexicon().words(args.word)
            # Morphy also finds the bases of a form. Put the word itself first.
            words.sort(key=lambda w: w.lemma().casefold() != args.word.casefold())
            if words:
                print(overview(words))
        case "lemmas":
            print("\n".join(dict.fromkeys(w.lemma() for w in lexicon().words())))
        case "forms":
            en = lexicon()
            for pos in "nvasr":
                for word in en.words(pos=pos):
                    for form in word.forms()[1:]:
                        print(f"{form}\t{word.lemma()}")
        case "license":
            print(attribution(wn.lexicons(lexicon=LEXICON)[0]), end="")


if __name__ == "__main__":
    main()
