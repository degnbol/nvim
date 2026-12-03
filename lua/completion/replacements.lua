-- Completion items that replace the keyword before the cursor with other words,
-- kept in the order of the source.
local Kind = vim.lsp.protocol.CompletionItemKind

local M = {}

--- Items that replace the keyword before the cursor. Every item matches the
--- keyword, and the items stay in the order of `words`.
--- @param ctx blink.cmp.Context
--- @param words string[] Replacements, best first.
--- @return blink.cmp.CompletionItem[] items
function M.items(ctx, words)
    local keyword = ctx.get_keyword()
    local row = ctx.cursor[1] - 1
    local range = {
        start = { line = row, character = ctx.bounds.start_col - 1 },
        ["end"] = { line = row, character = ctx.cursor[2] },
    }
    local items = {}
    for i, word in ipairs(words) do
        items[i] = {
            label = word,
            kind = Kind.Text,
            -- The same filterText gives all items the same fuzzy score, so
            -- sortText gives the order.
            filterText = keyword,
            sortText = ("%05d"):format(i),
            textEdit = { range = range, newText = word },
        }
    end
    return items
end

return M
