-- Open English WordNet definitions for completion items of words.
local M = {}

local script = vim.fn.stdpath("config") .. "/scripts/wordnet.py"
local notified_failure = false

--- Calls back with a copy of `item` that has the Open English WordNet senses
--- of its label as documentation. Calls back with `item` unchanged if `uv` is
--- not installed, the lexicon is not downloaded, or the word has no entry.
--- Fits blink.cmp.Source.resolve.
--- @param _ any The source.
--- @param item blink.cmp.CompletionItem
--- @param callback fun(item: blink.cmp.CompletionItem)
function M.resolve(_, item, callback)
    if vim.fn.executable("uv") == 0 then return callback(item) end
    vim.system({ script, "define", item.label }, { text = true }, vim.schedule_wrap(function(result)
        if result.code ~= 0 and not notified_failure then
            notified_failure = true
            vim.notify("wordnet.py define: " .. (result.stderr or ""), vim.log.levels.WARN)
        end
        local senses = result.stdout or ""
        if senses ~= "" then
            item = vim.tbl_extend("force", item, { documentation = { kind = "plaintext", value = senses } })
        end
        callback(item)
    end))
end

return M
