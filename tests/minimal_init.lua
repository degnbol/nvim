-- Minimal init for plenary tests.
-- The checkout in the cwd takes the place of the config dir and its after/ on
-- 'runtimepath'. They differ when the cwd is a worktree, and two checkouts on
-- 'runtimepath' load the config's modules from the wrong one and its `; extends`
-- queries twice.
local config, cwd = vim.fn.stdpath("config"), vim.fn.getcwd()
vim.opt.runtimepath = vim.tbl_map(function(dir)
    if dir == config then return cwd end
    if dir == config .. "/after" then return cwd .. "/after" end
    return dir
end, vim.opt.runtimepath:get())
if not vim.list_contains(vim.opt.runtimepath:get(), cwd) then vim.opt.runtimepath:prepend(cwd) end
-- Local plugins carry the grammars' queries; init.lua puts them on rtp too.
require("dev_plugins").add(vim.fn.getcwd())
-- Vendored plenary — clone with: make test-deps
vim.opt.runtimepath:append("rtps/plenary.nvim")
-- Specs create many [No Name] buffers; swap files collide and trigger E303.
vim.opt.swapfile = false
-- PlenaryBustedDirectory runs one nvim per spec file, each with this init, and
-- each would otherwise write the real shada: fixture paths into the file marks
-- and history, plus a leftover main.shada.tmp.X whenever a spec aborts. Exhaust
-- those tmp names and an interactive nvim can no longer write its own (E138).
vim.o.shadafile = "NONE"
-- Specs that cache (pkg-config index, generated compile databases) start cold and
-- leave the real cache alone.
vim.env.XDG_CACHE_HOME = vim.fn.tempname()
