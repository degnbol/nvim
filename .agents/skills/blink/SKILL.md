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

## Snippets

LuaSnip snippets come from the built-in `snippets` source with
`preset = 'luasnip'`. blink and LuaSnip
share the snippet jump keymaps `<C-.>` and `<C-,>`. Snippet authoring:
[snippets skill](../snippets/SKILL.md).

## Config completion providers

Custom blink.cmp providers and provider hooks built for this config. The data
files (Miller, PyMOL) are generated, not hand-maintained — regenerate after the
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
