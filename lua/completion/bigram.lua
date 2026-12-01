--- Ranks blink.cmp buffer-source items by the word before the cursor: an item
--- gets a score offset from how often it follows that word in the buffers of
--- visible windows (a bigram count).
local M = {}

local TOKEN = "[%w_\128-\255][%w_%-\128-\255]*"
local TOKENS = "()(" .. TOKEN .. ")()"
local MAX_BUFFER_BYTES = 200000 -- blink buffer source max_async_buffer_size

--- @type table<integer, { tick: integer, counts: table<string, table<string, integer>> }>
local cache = {}

--- Buffers in visible windows, except `nofile` buffers, each listed once.
--- @return integer[] bufnrs
function M.get_bufnrs()
    local bufnrs = vim.tbl_map(vim.api.nvim_win_get_buf, vim.api.nvim_list_wins())
    bufnrs = vim.tbl_filter(function(buf)
        return vim.bo[buf].buftype ~= "nofile"
    end, bufnrs)
    return vim.list.unique(bufnrs)
end

--- Counts word pairs. Words are lowercased tokens of letters, digits, `_`, `-`
--- (not first) and non-ASCII bytes. Two words form a pair only if whitespace,
--- with at most one line break, separates them.
--- @param lines string[]
--- @return table<string, table<string, integer>> counts counts[previous][next]
function M.count(lines)
    local counts = {}
    local prev
    for _, line in ipairs(lines) do
        local pos = 1
        for s, word, e in line:gmatch(TOKENS) do
            word = word:lower()
            if prev and not line:sub(pos, s - 1):find("%S") then
                local nexts = counts[prev] or {}
                counts[prev] = nexts
                nexts[word] = (nexts[word] or 0) + 1
            end
            prev, pos = word, e
        end
        if pos == 1 or line:find("%S", pos) then
            prev = nil
        end
    end
    return counts
end

--- Word pair counts of a buffer, cached until the buffer changes.
--- @param bufnr integer
--- @return table<string, table<string, integer>>|nil counts counts[previous][next], nil for a buffer over blink's max_async_buffer_size
function M.index(bufnr)
    local n_lines = vim.api.nvim_buf_line_count(bufnr)
    if vim.api.nvim_buf_get_offset(bufnr, n_lines) > MAX_BUFFER_BYTES then
        cache[bufnr] = nil
        return nil
    end
    local tick = vim.api.nvim_buf_get_changedtick(bufnr)
    local entry = cache[bufnr]
    if not entry or entry.tick ~= tick then
        entry = { tick = tick, counts = M.count(vim.api.nvim_buf_get_lines(bufnr, 0, -1, false)) }
        cache[bufnr] = entry
    end
    return entry.counts
end

--- The word that only whitespace, with at most one line break, separates from
--- the completion keyword.
--- @param ctx blink.cmp.Context
--- @return string|nil word lowercased, nil if no such word exists
function M.previous_word(ctx)
    local before = ctx.line:sub(1, ctx.bounds.start_col - 1)
    if before:find("%S") then
        local word = before:match("(" .. TOKEN .. ")%s+$")
        return word and word:lower()
    end
    local row = ctx.bounds.line_number
    if row < 2 then
        return nil
    end
    local above = vim.api.nvim_buf_get_lines(ctx.bufnr, row - 2, row - 1, false)[1]
    local word = above:match("(" .. TOKEN .. ")%s*$")
    return word and word:lower()
end

--- Score offset for a word pair seen `count` times: min(11, 9 + floor(log2 count)).
--- 9 exceeds blink's maximum frecency (6) plus proximity (2) bonus. 11 stays
--- below frizbee's prefix bonus (12), so a boosted mid-word fuzzy match ranks
--- below an unboosted prefix match.
--- @param count integer
--- @return integer offset 0 for count 0
function M.boost(count)
    if count < 1 then
        return 0
    end
    local _, exponent = math.frexp(count) -- count = m·2^exponent, 0.5 ≤ m < 1
    return math.min(11, 9 + exponent - 1)
end

--- blink.cmp `transform_items`: adds `boost` of the pair (previous word, item
--- label) to each item. Only in insert mode.
--- @param ctx blink.cmp.Context
--- @param items blink.cmp.CompletionItem[]
--- @return blink.cmp.CompletionItem[] items
function M.transform_items(ctx, items)
    local prev = ctx.mode == "default" and M.previous_word(ctx)
    if not prev then
        return items
    end
    local bufnrs = M.get_bufnrs()
    local nexts = {}
    for _, bufnr in ipairs(bufnrs) do
        local counts = M.index(bufnr)
        for word, n in pairs(counts and counts[prev] or {}) do
            nexts[word] = (nexts[word] or 0) + n
        end
    end
    for bufnr in pairs(cache) do
        if not vim.list_contains(bufnrs, bufnr) then
            cache[bufnr] = nil
        end
    end
    for _, item in ipairs(items) do
        item.score_offset = (item.score_offset or 0) + M.boost(nexts[item.label:lower()] or 0)
    end
    return items
end

return M
