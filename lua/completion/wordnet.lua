-- WordNet definitions for completion items of words.
local M = {}

--- Calls back with a copy of `item` that has the WordNet overview
--- (`wn <word> -over`) of its label as documentation; with `item` unchanged if
--- `wn` is not installed or has no entry. Fits blink.cmp.Source.resolve.
--- @param _ any The source.
--- @param item blink.cmp.CompletionItem
--- @param callback fun(item: blink.cmp.CompletionItem)
function M.resolve(_, item, callback)
    if vim.fn.executable("wn") == 0 then return callback(item) end
    -- wn's exit code is the sense count, not success.
    vim.system({ "wn", item.label, "-over" }, { text = true }, vim.schedule_wrap(function(result)
        local overview = (result.stdout or ""):gsub("^%s*\n", "")
        if overview ~= "" then
            item = vim.tbl_extend("force", item, { documentation = { kind = "plaintext", value = overview } })
        end
        callback(item)
    end))
end

return M
