-- blink.cmp source: the words of spell files, with WordNet definitions on resolve.
local Kind = vim.lsp.protocol.CompletionItemKind

--- @class completion.Dictionary : blink.cmp.Source
--- @field files string[] Word files in spellfile word-list format; earlier files come first.
--- @field items? blink.cmp.CompletionItem[] Built on first request.
local M = {}

--- @param opts { files: string[] }
function M.new(opts)
    return setmetatable({ files = opts.files }, { __index = M })
end

--- The words of word files in spellfile syntax (`:h spell-wordlist-format`).
--- @param paths string[] Files; missing ones are skipped.
--- @return string[] words Unique, in file order, at least 4 bytes. `#`
---   comments and `word/!` (bad word) entries are left out, other `/flags` removed.
function M.load(paths)
    local words, seen = {}, {}
    for _, path in ipairs(paths) do
        if vim.uv.fs_stat(path) then
            for line in io.lines(path) do
                if not line:match("^#") and not line:match("/!") then
                    local word = line:gsub("/.*", "")
                    if #word >= 4 and not seen[word] then
                        seen[word] = true
                        table.insert(words, word)
                    end
                end
            end
        end
    end
    return words
end

--- @param _ blink.cmp.Context
--- @param callback fun(response: blink.cmp.CompletionResponse)
function M:get_completions(_, callback)
    if not self.items then
        self.items = vim.tbl_map(function(word) return { label = word, kind = Kind.Text } end, M.load(self.files))
    end
    -- blink's list:append adds the provider score_offset to the returned
    -- tables, so the cached items would accumulate it on each request.
    for _, item in ipairs(self.items) do
        item.score_offset = 0
    end
    callback({ is_incomplete_forward = false, is_incomplete_backward = false, items = self.items })
end

--- Calls back with a copy of `item` that has the WordNet overview
--- (`wn <word> -over`) as documentation; with `item` unchanged if `wn` is not
--- installed or has no entry.
--- @param item blink.cmp.CompletionItem
--- @param callback fun(item: blink.cmp.CompletionItem)
function M:resolve(item, callback)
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
