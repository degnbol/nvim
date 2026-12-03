-- blink.cmp source: spelling suggestions for the keyword before the cursor, as
-- native i_CTRL-X_CTRL-S gives them.
local replacements = require "completion.replacements"

--- @class completion.Spell : blink.cmp.Source
local M = {}

function M.new()
    return setmetatable({}, { __index = M })
end

--- @param ctx blink.cmp.Context
--- @param callback fun(response: blink.cmp.CompletionResponse)
function M:get_completions(ctx, callback)
    local keyword = ctx.get_keyword()
    local words = keyword ~= "" and vim.fn.spellsuggest(keyword, 20) or {}
    callback({ is_incomplete_forward = true, is_incomplete_backward = true, items = replacements.items(ctx, words) })
end

return M
