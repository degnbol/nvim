# lsp-selection.nvim

LSP hover and definition requests for the Visual selection. Servers that
advertise a Range extension (rust-analyzer's `hoverRange`, this plugin's
`definitionRange`) get the selection as an LSP Range. Other servers get the
cursor position.

Requires Neovim 0.13. The plugin has no mappings and renders nothing.
`params(method)` gives per-client params for `vim.lsp.buf_request_all()`,
and `definition()` jumps to or lists the locations.

```lua
vim.keymap.set("x", "<C-]>", function() require("lsp-selection").definition() end)
```

Functions and the server capability contract: `:help lsp-selection`.

## Tests

```sh
make test
```
