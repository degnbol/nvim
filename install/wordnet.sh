#!/usr/bin/env zsh
# WordNet for the dictionary completion source: `wn` gives definitions, and the
# index lemmas become spell/wordnet.txt. Its license, which must ship with the
# word list, becomes spell/wordnet.LICENSE.
set -euo pipefail
cd ${0:A:h}/..
source ~/dotfiles/shell/inst.sh

command -v wn > /dev/null || inst wordnet
# brew, else the Linux package path.
dict=$(brew --prefix wordnet 2>/dev/null || true)/dict
[[ -d $dict ]] || dict=/usr/share/wordnet/dict
[[ -d $dict ]] || { print -u2 "WordNet dict not found"; exit 1 }

# Index lines start with the lemma; license lines start with two spaces.
# A `/` (counts/minute) would read as spellfile flags.
grep -hv '^  ' $dict/index.{noun,verb,adj,adv} | cut -d' ' -f1 | grep -v / | tr _ ' ' | sort -u > spell/wordnet.txt
grep '^  ' $dict/index.noun | sed -E 's/^  [0-9]+ ?//; s/ +$//' > spell/wordnet.LICENSE
