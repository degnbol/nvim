---@diagnostic disable: undefined-global
-- Tests for lua/completion/nvim_lua.lua: completion items from the live _G.

local nvim_lua = require("completion.nvim_lua")
local Kind = vim.lsp.protocol.CompletionItemKind

--- The item with `label` in `items`, or nil.
local function find(items, label)
    return vim.iter(items):find(function(item) return item.label == label end)
end

describe("completion.nvim_lua.items", function()
    after_each(function() _G.NvimLuaSpec = nil end)

    it("lists the functions of a real table path", function()
        local item = find(nvim_lua.items("vim.api"), "nvim_buf_set_lines")
        assert.is_not_nil(item)
        assert.are.equal(Kind.Function, item.kind)
    end)

    it("lists the fields of a plugin global", function()
        _G.NvimLuaSpec = { picker = {} }
        assert.are.same({ { label = "picker", kind = Kind.Struct } }, nvim_lua.items("NvimLuaSpec"))
    end)

    it("gives no items for a missing path", function()
        assert.are.same({}, nvim_lua.items("no.such"))
    end)

    it("gives no items when __index errors", function()
        assert.are.same({}, nvim_lua.items("vim.o.nosuch"))
    end)

    it("gives no items below a value that is not a table", function()
        _G.NvimLuaSpec = { count = 1 }
        assert.are.same({}, nvim_lua.items("NvimLuaSpec.count"))
    end)

    it("puts identifier keys first, skips _ keys, and kinds values", function()
        _G.NvimLuaSpec = { ["a.b"] = "x", run = print, _private = true, flag = false }
        local items = nvim_lua.items("NvimLuaSpec")
        assert.are.equal(3, #items)
        assert.are.same({ label = "a.b", kind = Kind.Value }, items[3])
        assert.are.equal(Kind.Function, find(items, "run").kind)
        assert.are.equal(Kind.Value, find(items, "flag").kind)
    end)
end)
