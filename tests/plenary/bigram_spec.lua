---@diagnostic disable: undefined-global
-- Tests for lua/completion/bigram.lua: n-gram boost of blink buffer items.

local bigram = require "completion.bigram"

--- A blink context for the cursor in the last line of the current buffer, after
--- setting the buffer to `lines`. The keyword is the last word of the line.
--- @param lines string[]
--- @param mode string|nil blink mode, default "default"
--- @param col integer|nil cursor column (0-based byte), default end of line
local function context_at_end(lines, mode, col)
    vim.api.nvim_buf_set_lines(0, 0, -1, false, lines)
    local line = lines[#lines]
    local start_col = line:find("[%w_%-]*$")
    col = col or #line
    return {
        mode = mode or "default",
        bufnr = vim.api.nvim_get_current_buf(),
        cursor = { #lines, col },
        line = line,
        bounds = { line_number = #lines, start_col = start_col, length = #line - start_col + 1 },
        -- blink's default keyword range "prefix" ends at the cursor
        get_keyword = function()
            return line:sub(start_col, col)
        end,
    }
end

local function items(labels)
    return vim.tbl_map(function(label)
        return { label = label, score_offset = -10 }
    end, labels)
end

local function offsets(result)
    local by_label = {}
    for _, item in ipairs(result) do
        by_label[item.label] = item.score_offset
    end
    return by_label
end

describe("completion.bigram.count", function()
    it("counts bigrams and trigrams, lowercased", function()
        local counts = bigram.count({ "Go ahead and go Ahead" })
        assert.are.same({
            go = { ahead = 2 },
            ahead = { ["and"] = 1 },
            ["and"] = { go = 1 },
            ["go ahead"] = { ["and"] = 1 },
            ["ahead and"] = { go = 1 },
            ["and go"] = { ahead = 1 },
        }, counts)
    end)

    it("resets on punctuation", function()
        assert.are.same({}, bigram.count({ "done. And, then" }))
        assert.are.same({ a = { b = 1 }, c = { d = 1 } }, bigram.count({ "a b. c d" }))
    end)

    it("counts a trigram across two line breaks", function()
        assert.are.same(
            { structural = { analysis = 1 }, analysis = { of = 1 }, ["structural analysis"] = { of = 1 } },
            bigram.count({ "structural", "analysis", "of" })
        )
    end)

    it("continues across one line break and resets on a blank line", function()
        assert.are.same({ structural = { analysis = 1 } }, bigram.count({ "structural  ", "  analysis", "", "next" }))
    end)

    it("resets across a line ending or starting with punctuation", function()
        assert.are.same({}, bigram.count({ "one;", "two", "- three" }))
    end)

    it("keeps hyphens and underscores inside tokens", function()
        assert.are.same({ ["re-run"] = { my_test = 1 } }, bigram.count({ "re-run my_test" }))
    end)
end)

describe("completion.bigram.previous_words", function()
    after_each(function()
        vim.cmd("enew!")
    end)

    local function previous_words(lines)
        return bigram.previous_words(context_at_end(lines))
    end

    it("returns up to two tokens before the keyword, nearest last", function()
        assert.are.same({ "go", "ahead" }, previous_words({ "so Go ahead a" }))
        assert.are.same({ "go" }, previous_words({ "Go a" }))
        assert.are.same({}, previous_words({ "a" }))
        assert.are.same({ "go" }, previous_words({ "Go " }))
    end)

    it("returns no tokens after punctuation", function()
        assert.are.same({}, previous_words({ "Go. a" }))
        assert.are.same({}, previous_words({ "foo.a" }))
        assert.are.same({}, previous_words({ "foo, o" }))
    end)

    it("continues across one or two line breaks", function()
        assert.are.same({ "a", "structural" }, previous_words({ "a Structural ", "  an" }))
        assert.are.same({ "structural", "analysis" }, previous_words({ "structural", "analysis", "o" }))
        assert.are.same({ "one", "two" }, previous_words({ "zero", "one", "two", "o" }))
    end)

    it("stops at a blank line or a line ending with punctuation", function()
        assert.are.same({}, previous_words({ "x y", "", "an" }))
        assert.are.same({}, previous_words({ "end.", "an" }))
        assert.are.same({ "two" }, previous_words({ "one.", "two", "o" }))
    end)

    it("returns no tokens when the keyword continues a token", function()
        -- the keyword pattern stops at the non-ASCII `ï`, which TOKEN includes
        assert.are.same({}, previous_words({ "go naïve" }))
    end)

    it("gives the context words that count uses for the same text", function()
        local lines = { "structural", "analysis", "o" }
        local words = previous_words(lines)
        assert.are.same({ o = 1 }, bigram.count(lines)[table.concat(words, " ")])
    end)
end)

describe("completion.bigram.boost", function()
    it("follows 9 + floor(log2 count), capped at 11", function()
        local expected = { [0] = 0, [1] = 9, [2] = 10, [3] = 10, [4] = 11, [1000] = 11 }
        for count, boost in pairs(expected) do
            assert.are.equal(boost, bigram.boost(count), "count " .. count)
        end
    end)
end)

describe("completion.bigram.backoff_boost", function()
    it("ranks trigram continuations first, then bigram counts of at least 2, then 1", function()
        local cases = { { 1, 1, 11 }, { 1, 9, 11 }, { 0, 9, 10 }, { 0, 2, 10 }, { 0, 1, 9 }, { 0, 0, 0 } }
        for _, case in ipairs(cases) do
            local n_trigram, n_bigram, boost = unpack(case)
            assert.are.equal(boost, bigram.backoff_boost(n_trigram, n_bigram), vim.inspect(case))
        end
    end)
end)

describe("completion.bigram.index", function()
    after_each(function()
        vim.cmd("enew!")
    end)

    it("reuses the counts until changedtick changes", function()
        vim.api.nvim_buf_set_lines(0, 0, -1, false, { "go ahead" })
        local first = bigram.index(vim.api.nvim_get_current_buf())
        assert.are.equal(first, bigram.index(vim.api.nvim_get_current_buf()))
        vim.api.nvim_buf_set_lines(0, 0, -1, false, { "go back" })
        local second = bigram.index(vim.api.nvim_get_current_buf())
        assert.are_not.equal(first, second)
        assert.are.same({ go = { back = 1 } }, second)
    end)

    it("skips buffers over 200000 bytes and measures a 200 KB re-index", function()
        local line = ("structural analysis of the go ahead "):rep(4)
        local lines = {}
        for i = 1, math.floor(199000 / (#line + 1)) do
            lines[i] = line
        end
        vim.api.nvim_buf_set_lines(0, 0, -1, false, lines)
        local t0 = vim.uv.hrtime()
        assert.is_not_nil(bigram.index(vim.api.nvim_get_current_buf()))
        print(("bigram: re-index of %d bytes took %.1f ms"):format(
            vim.api.nvim_buf_get_offset(0, #lines),
            (vim.uv.hrtime() - t0) / 1e6
        ))
        vim.api.nvim_buf_set_lines(0, -1, -1, false, { ("x"):rep(2000) })
        assert.is_nil(bigram.index(vim.api.nvim_get_current_buf()))
    end)
end)

describe("completion.bigram.transform_items", function()
    local saved_get_bufnrs = bigram.get_bufnrs

    before_each(function()
        bigram.get_bufnrs = function()
            return { vim.api.nvim_get_current_buf() }
        end
    end)
    after_each(function()
        bigram.get_bufnrs = saved_get_bufnrs
        vim.cmd("enew!")
    end)

    it("boosts seen pairs by count, ignoring case", function()
        local ctx = context_at_end({ "Go ahead, go ahead and go back.", "Go a" })
        local result = offsets(bigram.transform_items(ctx, items({ "ahead", "all", "and", "back", "Ahead" })))
        assert.are.same({ ahead = 0, all = -10, ["and"] = -10, back = -1, Ahead = 0 }, result)
    end)

    it("ranks the seen pair above frecent words", function()
        local ctx = context_at_end({ "go ahead", "go a" })
        local result = offsets(bigram.transform_items(ctx, items({ "ahead", "all" })))
        -- equal fuzzy score; max frecency 6 + proximity 2 for `all`
        assert.is_true(result.ahead > result.all + 6 + 2)
    end)

    it("leaves offsets unchanged after punctuation or without a seen pair", function()
        local after_punct = offsets(bigram.transform_items(context_at_end({ "go ahead", "go. a" }), items({ "ahead" })))
        local unseen = offsets(bigram.transform_items(context_at_end({ "go ahead", "so a" }), items({ "ahead" })))
        assert.are.same({ ahead = -10 }, after_punct)
        assert.are.same({ ahead = -10 }, unseen)
    end)

    it("boosts seen pairs for an empty keyword", function()
        local ctx = context_at_end({ "go back", "go " })
        assert.are.same({ back = -1 }, offsets(bigram.transform_items(ctx, items({ "back" }))))
    end)

    it("ranks a trigram continuation above a more frequent bigram continuation", function()
        local ctx = context_at_end({
            "structural analysis of",
            "data analysis output",
            "data analysis output",
            "data analysis output",
            "structural analysis o",
        })
        assert.are.same({ of = 1, output = 0 }, offsets(bigram.transform_items(ctx, items({ "of", "output" }))))
    end)

    it("uses the bigram scale without a trigram follower or second context word", function()
        local lines = { "analysis output", "analysis output", "analysis output", "analysis output" }
        local no_trigram = vim.list_extend(vim.deepcopy(lines), { "structural analysis o" })
        local one_word = vim.list_extend(vim.deepcopy(lines), { "analysis o" })
        assert.are.same({ output = 1 }, offsets(bigram.transform_items(context_at_end(no_trigram), items({ "output" }))))
        assert.are.same({ output = 1 }, offsets(bigram.transform_items(context_at_end(one_word), items({ "output" }))))
    end)

    it("ignores the item equal to the keyword", function()
        local ctx = context_at_end({
            "out here",
            "analysis output",
            "analysis output",
            "analysis output",
            "analysis output",
            "structural analysis Out",
        })
        -- `out` would enable the backoff tiers and limit `output` to 10
        local result = offsets(bigram.transform_items(ctx, items({ "out", "output" })))
        assert.are.same({ out = -10, output = 1 }, result)
    end)

    it("ignores the item equal to the word under a mid-word cursor", function()
        local lines = { "out here" }
        for _ = 1, 4 do
            table.insert(lines, "analysis output")
        end
        table.insert(lines, "structural analysis out")
        -- cursor after `o`: the keyword is `o`, the index counts `out`
        local ctx = context_at_end(lines, nil, #"structural analysis o")
        local result = offsets(bigram.transform_items(ctx, items({ "out", "output" })))
        assert.are.same({ out = -10, output = 1 }, result)
    end)

    it("leaves offsets unchanged outside the default mode", function()
        local ctx = context_at_end({ "go ahead", "go a" }, "cmdline")
        assert.are.same({ ahead = -10 }, offsets(bigram.transform_items(ctx, items({ "ahead" }))))
    end)
end)

describe("completion.bigram.get_bufnrs", function()
    after_each(function()
        vim.cmd("only")
    end)

    it("lists a buffer shown in two windows once and skips nofile buffers", function()
        vim.cmd("enew!")
        local buf = vim.api.nvim_get_current_buf()
        vim.cmd("split")
        vim.cmd("new")
        vim.bo.buftype = "nofile"
        assert.are.same({ buf }, bigram.get_bufnrs())
    end)
end)
