#!/usr/bin/env zsh
# Lists the zsh completions of the line given as $1, one per line, as
# `word -- description`, or `word` if there is no description.
#
# A full interactive shell would load antidote's zle plugins (fzf-tab,
# syntax-highlighting, autosuggestions) and a colored prompt. Those emit escape
# sequences and perturb init timing, racing the zpty capture sync so terminal
# control bytes intermittently leak as bogus completion items.
#
# Instead: `zsh -f` (no rc, so none of those plugins load) + just the user's
# completion config (fpath, compinit, zstyles). Deterministic, no escapes, and
# custom fpath completions still resolve. capture_shared.zsh holds the compadd
# hook that writes the completions.
zmodload zsh/zpty || { echo 'error: missing module zsh/zpty' >&2; exit 1 }

zpty z zsh -f -i
zpty -w z " source ~/dotfiles/config/zsh/completion.zsh"
# Drop completion.zsh's matcher-list: each of its match specs is a separate
# completion pass, and the compadd hook captures every pass, so each
# candidate surfaces once per spec. blink does its own fuzzy matching, so
# zsh's case-insensitive and substring match specs are redundant anyway.
# Drop its _expand too: it succeeds on any word with a $, so _complete never
# runs and such a word gets its expansion, never the directory contents.
# One line: the shared script reads only 4 lines of output while it waits for
# "ok", and each extra `zpty -w` adds output.
zpty -w z " zstyle ':completion:*' matcher-list ''; zstyle ':completion:*' completer _complete _match"
source ${0:A:h}/capture_shared.zsh
