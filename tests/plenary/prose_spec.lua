---@diagnostic disable: undefined-global
-- Tests for lua/completion/prose.lua: whether a buffer position is prose.

local prose = require("completion.prose")

vim.cmd("filetype plugin off")

--- A fresh buffer with `lines` and filetype `ft`, with tree-sitter
--- highlighting started for `lang` (if given) and parsed.
local function buffer(lines, ft, lang)
    local bufnr = vim.api.nvim_create_buf(true, false)
    vim.api.nvim_buf_set_lines(bufnr, 0, -1, false, lines)
    vim.bo[bufnr].filetype = ft
    if lang then
        vim.treesitter.start(bufnr, lang)
        vim.treesitter.get_parser(bufnr):parse(true)
    end
    return bufnr
end

describe("completion.prose.is_prose", function()
    it("is true in a Lua comment, also at its end", function()
        local bufnr = buffer({ "local x = 1 -- some words" }, "lua", "lua")
        assert.is_true(prose.is_prose(bufnr, 0, 18))
        assert.is_true(prose.is_prose(bufnr, 0, 25))
    end)

    it("takes 0 for the current buffer", function()
        local bufnr = buffer({ "local x = 1 -- some words" }, "lua", "lua")
        vim.api.nvim_set_current_buf(bufnr)
        assert.is_true(prose.is_prose(0, 0, 18))
    end)

    it("is false in Lua code, also at col 0", function()
        local bufnr = buffer({ "local x = 1 -- some words" }, "lua", "lua")
        assert.is_false(prose.is_prose(bufnr, 0, 8))
        assert.is_false(prose.is_prose(bufnr, 0, 0))
    end)

    it("is true in a markdown paragraph and false in fenced code", function()
        local bufnr = buffer({ "Some words here.", "", "```", "some code", "```" }, "markdown", "markdown")
        assert.is_true(prose.is_prose(bufnr, 0, 6))
        assert.is_false(prose.is_prose(bufnr, 3, 6))
    end)

    it("is true in a comment inserted without redraw once its row is parsed", function()
        local bufnr = buffer({ "local x = 1" }, "lua", "lua")
        vim.api.nvim_buf_set_text(bufnr, 0, 11, 0, 11, { " -- new words" })
        vim.treesitter.get_parser(bufnr):parse({ 0, 1 })
        assert.is_true(prose.is_prose(bufnr, 0, 24))
    end)

    it("is true in a text buffer without tree-sitter", function()
        local bufnr = buffer({ "some words" }, "text")
        assert.is_true(prose.is_prose(bufnr, 0, 4))
    end)

    it("is false in a code buffer without tree-sitter", function()
        local bufnr = buffer({ "local x = 1" }, "lua")
        assert.is_false(prose.is_prose(bufnr, 0, 4))
    end)
end)
