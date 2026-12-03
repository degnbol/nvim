-- blink.cmp source: the keys of the live Lua tables in this nvim (_G), after a
-- dotted path. Gives runtime globals and loaded modules (Snacks.*, MiniClue.*,
-- package.loaded.*), which lua_ls does not know.
local Kind = vim.lsp.protocol.CompletionItemKind

--- @class completion.NvimLua : blink.cmp.Source
local M = {}

local value_kinds = {
    ["function"] = Kind.Function,
    table = Kind.Struct,
    string = Kind.Value,
    number = Kind.Value,
    boolean = Kind.Value,
}

function M.new()
    return setmetatable({}, { __index = M })
end

function M:enabled()
    return vim.bo.filetype == "lua"
end

function M:get_trigger_characters()
    return { "." }
end

--- Completion items for the keys of the table at a dotted path in _G.
--- Identifier keys come first, then the others; keys that start with `_` are left out.
--- Indexing runs `__index` metamethods, so it can load lazy modules (`vim.lsp`).
--- @param path string Dotted path from _G, e.g. "vim.api". An empty string gives the keys of _G.
--- @return blink.cmp.CompletionItem[] items Empty if a segment is not a table or its `__index` errors.
function M.items(path)
    -- selene: allow(global_usage)
    local target = _G
    for name in path:gmatch("[^.]+") do
        -- vim.o.nosuch and Snacks.nosuch raise errors from __index.
        local ok, value = pcall(function() return target[name] end)
        if not ok or type(value) ~= "table" then return {} end
        target = value
    end

    local identifiers, others = {}, {}
    for key, value in pairs(target) do
        local label = tostring(key)
        if not label:match("^_") then
            local item = { label = label, kind = value_kinds[type(value)] or Kind.Field }
            table.insert(label:match("^[%a_][%w_]*$") and identifiers or others, item)
        end
    end
    return vim.list_extend(identifiers, others)
end

--- @param ctx blink.cmp.Context
--- @param callback fun(response: blink.cmp.CompletionResponse)
function M:get_completions(ctx, callback)
    local path = ctx.line:sub(1, ctx.bounds.start_col - 1):match("([%w_.]+)%.$")
    callback({
        is_incomplete_forward = false,
        is_incomplete_backward = false,
        items = path and not path:find("..", 1, true) and M.items(path) or {},
    })
end

return M
