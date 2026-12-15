-- Fallback 'commentstring' for a buffer whose filetype gives none. Set
-- buffer-local instead of as the global default, so that
-- vim.filetype.get_option still gives "" for such a filetype: `gc` uses that
-- value for each filetype of a tree-sitter language, and a non-empty value of a
-- filetype alias (e.g. `typc` for the typst parser) replaces the real one.
-- get_option sets the filetype in an unlisted scratch buffer that is never
-- entered, hence BufEnter for every buffer but FileType only for listed ones.

local fallback = "#%s"

local function set_fallback(buf)
    if vim.bo[buf].commentstring == "" then vim.bo[buf].commentstring = fallback end
end

local grp = vim.api.nvim_create_augroup("commentstring_fallback", { clear = true })
vim.api.nvim_create_autocmd("BufEnter", {
    group = grp,
    callback = function(args) set_fallback(args.buf) end,
})
vim.api.nvim_create_autocmd("FileType", {
    group = grp,
    callback = function(args)
        if vim.bo[args.buf].buflisted then set_fallback(args.buf) end
    end,
})
