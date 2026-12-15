-- Whether text at a buffer position is prose: the region spell checking covers.
local M = {}

--- Filetypes whose whole text is prose when no tree-sitter highlighter runs.
M.filetypes = { "text", "gitcommit", "mail", "tex", "asciidoc" }

--- Whether the character before a position is in prose.
--- With a tree-sitter highlighter, prose is a `spell` capture without a `nospell`
--- capture, as in spell checking. Without one, prose is a buffer of one of M.filetypes.
--- The tree must be current; this function does not parse.
--- @param bufnr integer 0 for the current buffer.
--- @param row integer 0-based row.
--- @param col integer 0-based byte column. The character before it is tested.
--- @return boolean
function M.is_prose(bufnr, row, col)
    if bufnr == 0 then bufnr = vim.api.nvim_get_current_buf() end
    if not vim.treesitter.highlighter.active[bufnr] then
        return vim.list_contains(M.filetypes, vim.bo[bufnr].filetype)
    end
    local spell = false
    for _, capture in ipairs(vim.treesitter.get_captures_at_pos(bufnr, row, math.max(col - 1, 0))) do
        if capture.capture == "nospell" then return false end
        spell = spell or capture.capture == "spell"
    end
    return spell
end

return M
