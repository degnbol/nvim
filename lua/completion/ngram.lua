--- Ranks blink.cmp buffer-source items by the one or two words before the
--- completion keyword: an item gets a score offset from how often it follows
--- those words in the buffers of visible windows (trigram counts, with backoff
--- to bigram counts).
local M = {}

local TOKEN_CHAR = "[%w_%-\128-\255]"
local TOKEN = "[%w_\128-\255]" .. TOKEN_CHAR .. "*"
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

--- Calls `on_word` for each word of `lines`, with its context: the up to two
--- words before it. A word is in the context only if whitespace, with at most
--- one line break, separates it from the next word. Words are lowercased
--- tokens of letters, digits, `_`, `-` (not first) and non-ASCII bytes.
--- @param lines string[]
--- @param on_word fun(word: string, w1: string|nil, w2: string|nil) w2: the word before `word`, w1: the word before w2; nil if no such context word
local function chain(lines, on_word)
    local w1, w2
    for _, line in ipairs(lines) do
        local pos = 1
        for s, word, e in line:gmatch(TOKENS) do
            word = word:lower()
            if line:sub(pos, s - 1):find("%S") then
                w1, w2 = nil, nil
            end
            on_word(word, w1, w2)
            w1, w2, pos = w2, word, e
        end
        if pos == 1 or line:find("%S", pos) then
            w1, w2 = nil, nil
        end
    end
end

--- Counts the words that follow one or two context words (see `chain`).
--- @param lines string[]
--- @return table<string, table<string, integer>> counts counts[context][word]: times the lowercased word follows context; context is `w2` (bigram) or `w1 .. " " .. w2` (trigram)
function M.count(lines)
    local counts = {}
    local function add(context, word)
        local nexts = counts[context] or {}
        counts[context] = nexts
        nexts[word] = (nexts[word] or 0) + 1
    end
    chain(lines, function(word, w1, w2)
        if w2 then
            add(w2, word)
        end
        if w1 then
            add(w1 .. " " .. w2, word)
        end
    end)
    return counts
end

--- Bigram and trigram counts of a buffer, cached until the buffer changes.
--- @param bufnr integer
--- @return table<string, table<string, integer>>|nil counts see `M.count`, nil for a buffer over blink's max_async_buffer_size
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

--- The context words of the completion keyword (see `chain`). A trigram spans
--- at most three lines, so the two lines above the keyword are sufficient.
--- @param ctx blink.cmp.Context
--- @return string[] words lowercased, nearest last; empty if no word comes before the keyword or if the text before the keyword ends in a token character
function M.previous_words(ctx)
    local prefix = ctx.line:sub(1, ctx.bounds.start_col - 1)
    if prefix:find(TOKEN_CHAR .. "$") then
        return {}
    end
    local row = ctx.bounds.line_number
    local lines = vim.api.nvim_buf_get_lines(ctx.bufnr, math.max(0, row - 3), row - 1, false)
    -- a sentinel token in place of the keyword gets the keyword's context words
    table.insert(lines, prefix .. "x")
    local context_w1, context_w2
    chain(lines, function(_, w1, w2)
        context_w1, context_w2 = w1, w2
    end)
    if context_w1 then
        return { context_w1, context_w2 }
    end
    return context_w2 and { context_w2 } or {}
end

--- Score offset for a bigram seen `count` times: min(11, 9 + floor(log2 count)).
--- 9 exceeds blink's maximum frecency (6) plus proximity (2) bonus. 11 stays
--- below frizbee's prefix bonus (12), so a boosted mid-word fuzzy match ranks
--- below an unboosted prefix match if frecency and proximity are equal.
--- @param count integer
--- @return integer offset 0 for count 0
function M.boost(count)
    if count < 1 then
        return 0
    end
    local _, exponent = math.frexp(count) -- count = m·2^exponent, 0.5 ≤ m < 1
    return math.min(11, 9 + exponent - 1)
end

--- Score offset with backoff from trigram to bigram counts: a word that follows
--- the trigram context gets 11, else a bigram count of 2 or more gets 10, else
--- a bigram count of 1 gets 9.
--- @param n_trigram integer times the word follows the two context words
--- @param n_bigram integer times the word follows the nearest context word
--- @return integer offset 0 if both counts are 0
function M.backoff_boost(n_trigram, n_bigram)
    if n_trigram > 0 then
        return 11
    end
    return n_bigram >= 2 and 10 or n_bigram == 1 and 9 or 0
end

--- blink.cmp `transform_items`: adds a score offset from the n-gram counts of
--- (context words, item label) to each item. If any item follows both context
--- words, the offset is `backoff_boost`, else `boost` of the bigram count. An
--- item equal to the word under the cursor gets no offset and does not count
--- as a trigram continuation, since the index counts that word. Only in insert
--- mode. Removes cached counts of buffers that are no longer visible.
--- @param ctx blink.cmp.Context
--- @param items blink.cmp.CompletionItem[]
--- @return blink.cmp.CompletionItem[] items the input table, with score_offset changed
function M.transform_items(ctx, items)
    local words = ctx.mode == "default" and M.previous_words(ctx) or {}
    if #words == 0 then
        return items
    end
    local bigram_context = words[#words]
    local trigram_context = #words == 2 and table.concat(words, " ")
    local bufnrs = M.get_bufnrs()
    local n_bigrams, n_trigrams = {}, {}
    for _, bufnr in ipairs(bufnrs) do
        local counts = M.index(bufnr) or {}
        for word, n in pairs(counts[bigram_context] or {}) do
            n_bigrams[word] = (n_bigrams[word] or 0) + n
        end
        for word, n in pairs(trigram_context and counts[trigram_context] or {}) do
            n_trigrams[word] = (n_trigrams[word] or 0) + n
        end
    end
    for bufnr in pairs(cache) do
        if not vim.list_contains(bufnrs, bufnr) then
            cache[bufnr] = nil
        end
    end
    -- full bounds: get_keyword() ends at the cursor, the index counts the whole word
    local b = ctx.bounds
    local word = ctx.line:sub(b.start_col, b.start_col + b.length - 1):lower()
    local labels = {}
    local has_trigram = false
    for i, item in ipairs(items) do
        local label = item.label:lower()
        if label ~= word then
            labels[i] = label
            has_trigram = has_trigram or n_trigrams[label] ~= nil
        end
    end
    for i, item in ipairs(items) do
        local label = labels[i]
        if label then
            local n_bigram = n_bigrams[label] or 0
            local boost = has_trigram and M.backoff_boost(n_trigrams[label] or 0, n_bigram) or M.boost(n_bigram)
            item.score_offset = (item.score_offset or 0) + boost
        end
    end
    return items
end

return M
