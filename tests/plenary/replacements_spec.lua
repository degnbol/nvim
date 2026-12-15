---@diagnostic disable: undefined-global
-- Tests for lua/completion/replacements.lua: items that replace the keyword before the cursor.

local replacements = require("completion.replacements")

describe("completion.replacements.items", function()
    it("replaces the keyword before the cursor, in the order of the words", function()
        -- Line "a recieve b", cursor after "recie" (keyword "recie", 1-based start 3).
        local ctx = {
            get_keyword = function() return "recie" end,
            cursor = { 2, 7 },
            bounds = { start_col = 3, length = 7 },
        }
        local range = { start = { line = 1, character = 2 }, ["end"] = { line = 1, character = 7 } }
        assert.are.same({
            { label = "receive", kind = vim.lsp.protocol.CompletionItemKind.Text, filterText = "recie",
                sortText = "00001", textEdit = { range = range, newText = "receive" } },
            { label = "relieve", kind = vim.lsp.protocol.CompletionItemKind.Text, filterText = "recie",
                sortText = "00002", textEdit = { range = range, newText = "relieve" } },
        }, replacements.items(ctx, { "receive", "relieve" }))
    end)
end)
