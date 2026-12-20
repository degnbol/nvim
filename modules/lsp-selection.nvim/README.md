# lsp-selection.nvim

LSP hover and definition for the Visual selection, through core
`vim.lsp.buf.hover()` and `vim.lsp.buf.definition()`. Servers that advertise
a Range extension (rust-analyzer's `hoverRange`, this plugin's
`definitionRange`) get the selection as an LSP Range. Other servers get the
cursor position.

Requires Neovim 0.13. The plugin has no mappings.

```lua
local sel = require("lsp-selection")
vim.keymap.set("x", "K", function() sel.with_selection(vim.lsp.buf.hover) end)
vim.keymap.set("x", "<C-]>", function() sel.with_selection(vim.lsp.buf.definition) end)
```

The function and the server capability contract: `:help lsp-selection`.

## Tests

```sh
make test
```
