#!/usr/bin/env zsh

source ~/dotfiles/shell/inst.sh

if [ `uname` = "Darwin" ]; then
    brew install coursier/formulas/coursier
    cs setup
    append_once 'export PATH="$PATH:$HOME/Library/Application\ Support/Coursier/bin"' ${ZDOTDIR:-$HOME/dotfiles/config/zsh}/.zshrc
else
    curl -fL "https://github.com/VirtusLab/coursier-m1/releases/latest/download/cs-aarch64-pc-linux.gz" | gzip -d > cs
    chmod +x ./cs
    ./cs setup
    append_once 'export PATH="$PATH:$HOME/.local/share/coursier/bin"' ${ZDOTDIR:-$HOME/dotfiles/config/zsh}/.zshrc
    rm ./cs
fi

