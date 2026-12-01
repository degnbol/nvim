---@diagnostic disable: undefined-global
-- Tests for lua/completion/bigram.lua: previous-word boost of blink buffer items.

local bigram = require "completion.bigram"

--- A blink context for the cursor at the end of the last line of the current
--- buffer, after setting the buffer to `lines`.
local function context_at_end(lines, mode)
    vim.api.nvim_buf_set_lines(0, 0, -1, false, lines)
    local line = lines[#lines]
    local start_col = line:find("[%w_%-]*$")
    return {
        mode = mode or "default",
        bufnr = vim.api.nvim_get_current_buf(),
        cursor = { #lines, #line },
        line = line,
        bounds = { line_number = #lines, start_col = start_col, length = #line - start_col + 1 },
        get_keyword = function()
            return line:sub(start_col)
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
    it("counts adjacent pairs, lowercased", function()
        local counts = bigram.count({ "Go ahead and go Ahead" })
        assert.are.same({ go = { ahead = 2 }, ahead = { ["and"] = 1 }, ["and"] = { go = 1 } }, counts)
    end)

    it("resets on punctuation", function()
        assert.are.same({}, bigram.count({ "done. And, then" }))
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

describe("completion.bigram.previous_word", function()
    after_each(function()
        vim.cmd("enew!")
    end)

    it("returns the token before the keyword", function()
        assert.are.equal("go", bigram.previous_word(context_at_end({ "Go a" })))
    end)

    it("returns nil after punctuation", function()
        assert.is_nil(bigram.previous_word(context_at_end({ "Go. a" })))
        assert.is_nil(bigram.previous_word(context_at_end({ "foo.a" })))
    end)

    it("falls back to the last token of the line above", function()
        assert.are.equal("structural", bigram.previous_word(context_at_end({ "a Structural ", "  an" })))
    end)

    it("returns nil when the line above is blank or ends with punctuation", function()
        assert.is_nil(bigram.previous_word(context_at_end({ "", "an" })))
        assert.is_nil(bigram.previous_word(context_at_end({ "end.", "an" })))
        assert.is_nil(bigram.previous_word(context_at_end({ "an" })))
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
