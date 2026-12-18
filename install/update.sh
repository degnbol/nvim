#!/usr/bin/env zsh
set -euo pipefail
# update and override miller syntax highlight file
wget -O $XDG_CONFIG_HOME/nvim/syntax/mlr.vim https://raw.githubusercontent.com/johnkerl/miller/main/vim/syntax/mlr.vim
wget -O $XDG_CONFIG_HOME/nvim/lua/surround.lua https://raw.githubusercontent.com/echasnovski/mini.nvim/main/lua/mini/surround.lua

# update tree-sitter-cli, which builds the parsers below
command -v rustup > /dev/null && rustup update
cargo install --locked tree-sitter-cli

# force: update without the confirmation buffer (:h vim.pack.update()).
nvim --headless -i NONE '+lua vim.pack.update(nil, { force = true })' +qa

# Parsers: install the missing ones (the task lua/plugins/treesitter.lua starts)
# and update the rest. Wait for both, as +qa would stop the builds.
nvim --headless -i NONE "+lua require('nvim-treesitter')._install_task:wait(); require('nvim-treesitter').update():wait()" +qa

# rebuild the typst code-mode parser (bump $SHA in the script to update it)
${0:h}/tree-sitter-typc.sh
