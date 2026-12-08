#!/usr/bin/env zsh
# Open English WordNet for the dictionary completion source: its lemmas become
# spell/wordnet.txt, and its attribution, which must ship with the word list,
# spell/wordnet.LICENSE.
set -euo pipefail
cd ${0:A:h}
cd $(git root)

scripts/wordnet.py download
# A `/` (km/s) would read as spellfile flags.
scripts/wordnet.py lemmas | grep -v / | LC_ALL=C sort > spell/wordnet.txt
scripts/wordnet.py license > spell/wordnet.LICENSE
