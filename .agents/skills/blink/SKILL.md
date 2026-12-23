---
name: blink
description: This config's blink.cmp setup and custom completion providers (Miller DSL, PyMOL, n-gram ranking of buffer items, typst `:` keywords). Use when editing lua/plugins/blink.lua or lua/completion/*, or debugging completion item order in this config. General blink.cmp behaviour is in ~/dotfiles/agents/docs/neovim/blink.md.
---

# blink.cmp in this config

Config in `lua/plugins/blink.lua`.

## Typst `:` keywords

Tinymist declares the trigger characters `#`, `(`, `<`, `,`, `.`, `:`, `/`,
`"`, `@`. In typst buffers, `blink.lua` makes `:` a keyword character (blocked
trigger character and wrapped `fuzzy.is_keyword_character` and
`fuzzy.get_keyword_range`), so the keyword of `@fig:my` is `fig:my`.

## Prose words in the default sources

`sources.default` and every `sources.per_filetype` list are functions
(`with_prose` in `blink.lua`). They add the `dictionary` provider when the
character before the cursor is prose (`lua/completion/prose.lua`): a
tree-sitter `spell` capture without `nospell`, or, without a tree-sitter
highlighter, a filetype in `prose.filetypes`.

## CTRL-X chords

Insert-mode CTRL-X chords call `cmp.show({ providers })`, in place of native
ins-completion, plus `<C-x><C-/>` for snippets (`request_modes` in
`blink.lua`):

| Chord | Providers |
|---|---|
| `<C-x><C-k>` | `dictionary_full` (the `dictionary` files plus Open English WordNet lemmas, `spell/wordnet.txt`) |
| `<C-x><C-t>` | `thesaurus` ('thesaurus' files); see below |
| `<C-x><C-s>`, `<C-x>s` | `spell` (`spellsuggest()`) |
| `<C-x><C-f>` | `path` |
| `<C-x><C-o>` | `lsp` where 'omnifunc' is `vim.lsp.omnifunc`, else `omni` |
| `<C-x><C-n>`, `<C-x><C-p>` | `buffer` |
| `<C-x><C-/>` | `snippets`, `lsp_snippets` |

Other chords stay native. `min_keyword_length` of `spell`, `dictionary` and
`dictionary_full` is 0 for an explicit request: a chord, `<C-space>` or
`<C-n>` (`ctx.trigger.initial_kind == 'manual'`).

A synonym replaces the word instead of finishing it, so `<C-x><C-t>`
(`thesaurus.request`) deletes the whole keyword under the cursor and lists its
synonyms. Typed text then filters the synonyms. `<C-c>`
(`thesaurus.cancel`) puts the word back. A selected synonym shows its WordNet
definitions, as dictionary words do (`completion/wordnet.lua`, which runs
`scripts/wordnet.py define`).

'thesaurus' is `thesaurus/english.ranked.txt`: per word, up to 30 synonyms,
forms of the word removed, most similar first by cosine similarity of
counter-fitted word vectors (fitted to synonymy and antonymy, so antonyms
rank low), then of GloVe vectors for synonyms without one. A word without a
line is looked up as its base in `english.forms.txt` (`dogs dog`, `ran run`). Both are byte-sorted and read by binary search
(`thesaurus.lookup`). After `english.txt` changes, regenerate them with
`install/thesaurus_rank.py`; install does not run it, as it downloads the
counter-fitted vectors (~65 MB) and GloVe (~800 MB). `thesaurus_rank.py` reads
irregular forms from `scripts/wordnet.py forms`, which needs the lexicon that
install downloads.

## Snippets

LuaSnip snippets come from the built-in `snippets` source with
`preset = 'luasnip'`. blink and LuaSnip
share the snippet jump keymaps `<C-.>` and `<C-,>`. Snippet authoring:
[snippets skill](../snippets/SKILL.md).

## Late agentic.nvim slash commands

On `User AgenticSlashCommandsChanged`, `blink.lua` queries the sources again
(blink.md § `isIncomplete` and response caching), unless an item is
explicitly selected.

## Testing the menu

Keys from `nvim_input` in `--headless` do not trigger blink. Run nvim in tmux
(probe skill) and send keys one per `send-keys` call: blink loads on the
first `InsertEnter` and misses keys that arrive in the same batch. Log
`require('blink.cmp.completion.list').items` from a timer to read the list.

## Merged items

Items of different sources that insert the same text show as one item
(`lua/completion/merge.lua`), which wraps the blink internals `list.fuzzy` and
`sources.resolve`.

## Config completion providers

Custom blink.cmp providers and provider hooks built for this config. The data
files (Miller, PyMOL, sioyek) are generated, not hand-maintained — regenerate after the
upstream tool upgrades.

- `nvim_lua` (`lua/completion/nvim_lua.lua`): keys of the live table in `_G`
  at the dotted path before the cursor.
- `zsh` (`lua/completion/zsh/blink_zsh.lua`): zsh compsys completions of the
  text before the cursor, from `lua/completion/zsh/capture.zsh`.

### Miller DSL (`blink_mlr`)

Inside `put`/`filter` DSL strings:
- After `$` → column names from referenced input files.
- Otherwise → DSL builtin functions (223), keywords (40), special variables (14).

Data generated from `mlr -F` and `mlr -K` by
`lua/completion/mlr/miller_functions.json.sh` → `miller_functions.json`.
Regenerate after Miller upgrades.

### sioyek (`blink_sioyek`)

Option names in prefs files. Command names in keys files and in the values
of command options, `new_macro` and `keymap`. Command names include the
per-option commands (`setconfig_<option>` etc.) and the user commands (names
that start with `_`) of the prefs file: the buffer itself, or
`prefs_user.config` next to a keys file.

Data generated from the sioyek source and docs by
`lua/completion/sioyek/sioyek.json.py` → `sioyek.json`.

### PyMOL

Three independent data sources (not derivations of each other):

1. **`lsp_ext/pymol-open-source/modules/pymol/`** — vendored pymol source, added
   to `$PYTHONPATH` in `plugin/paths.lua` so basedpyright resolves `from pymol
   import cmd` (type info, hover, go-to-definition).
2. **`lua/completion/pymol/pymol.html`** — command reference from
   `cmd.write_html_ref()` (usage/args/examples). Not currently wired into
   completions.
3. **`lua/completion/pymol/pymol_settings_descriptions/*.md`** — scraped from the
   PyMOL Wiki. Used by the `pymol_settings` provider
   (`lua/completion/pymol/blink_pymol_settings.lua`), which completes settings
   inside `set()`/`cmd.set()` calls.

`lua/completion/pymol/blink_pymol_select.lua` completes selection keywords,
builtins, operators, and representation names inside Python strings. Activates
only where the `pymol_select` treesitter injection is active (checks
`parser:language_for_range():lang()`) — no completions in docstrings or
non-pymol strings.

Loading is conditional: `ftplugin/python.lua` scans the first 10 lines for
`import.*pymol` (or `<localleader>+` manually), setting `vim.g.loaded_pymol`
which gates the blink providers.

### N-gram ranking (`buffer` provider)

`lua/completion/ngram.lua` raises the `score_offset` of a buffer item if it
follows the one or two words before the keyword in the buffers the buffer
source reads (`ngram.get_bufnrs`): trigram counts, with backoff to bigram
counts. The docstring of `boost` gives the reasons for the boost values; the
docstring of `transform_items` tells when `backoff_boost` applies.

`transform_items` runs once per provider list. blink reuses the list while the
user types keyword characters, so `transform_items` can compute the previous
words once.
