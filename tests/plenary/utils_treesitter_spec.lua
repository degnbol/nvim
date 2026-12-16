---@diagnostic disable: undefined-global
local ts = require "utils/treesitter"

--- Scratch buffer of `lines` with `filetype`, its parser parsed when it has one.
--- @param lines string[]
--- @param filetype string
--- @return integer buf
local function open(lines, filetype)
    local buf = vim.api.nvim_create_buf(false, true)
    vim.api.nvim_buf_set_lines(buf, 0, -1, false, lines)
    vim.bo[buf].filetype = filetype
    local parser = vim.treesitter.get_parser(buf, nil, { error = false })
    if parser then parser:parse(true) end
    return buf
end

-- Language options come from vim.filetype.get_option, which sources ftplugins
-- only with `:filetype plugin on`. It caches the result per filetype, so the
-- setting must not change between tests.
vim.cmd "filetype plugin on"

describe("option_at", function()
    it("is the value of the language tree's filetype", function()
        local buf = open({ "local x = 1" }, "lua")
        assert.are.equal(":---,:--", ts.option_at(buf, { 0, 0 }, "comments"))
    end)

    it("skips an injected language that is not a filetype", function()
        local injections = ts.read_query("lua", "injections")
        vim.treesitter.query.set("lua", "injections",
            '((comment_content) @injection.content (#set! injection.language "markdown_inline"))')
        local buf = open({ "--- doc text" }, "lua")
        -- What a language that is not a filetype gets from get_option.
        local global_commentstring = vim.go.commentstring
        vim.go.commentstring = "#%s"
        local commentstring = ts.option_at(buf, { 0, 6 }, "commentstring")
        vim.go.commentstring = global_commentstring
        vim.treesitter.query.set("lua", "injections", injections)
        assert.are.equal("markdown_inline", ts.lang_tree_at(buf, { 0, 6 }):lang())
        assert.are.equal("-- %s", commentstring)
    end)

    it("is the buffer's value without a parser", function()
        local buf = open({ "x" }, "")
        vim.bo[buf].comments = ":;"
        assert.are.equal(":;", ts.option_at(buf, { 0, 0 }, "comments"))
    end)
end)

describe("commentstring_at", function()
    it("is the buffer option without a parser", function()
        local buf = open({ "x" }, "")
        vim.bo[buf].commentstring = "; %s"
        assert.are.equal("; %s", ts.commentstring_at(buf, { 0, 0 }))
    end)

    it("is the commentstring of the language tree's filetype", function()
        local buf = open({ "local x = 1" }, "lua")
        vim.bo[buf].commentstring = "; %s"
        assert.are.equal("-- %s", ts.commentstring_at(buf, { 0, 0 }))
    end)

    -- Last: replaces lua's highlights query for the rest of this nvim.
    it("prefers a capture's bo.commentstring metadata", function()
        vim.treesitter.query.set("lua", "highlights",
            '((identifier) @variable (#set! bo.commentstring "## %s"))')
        local buf = open({ "local x = 1" }, "lua")
        vim.treesitter.start(buf, "lua")
        assert.are.equal("## %s", ts.commentstring_at(buf, { 0, 6 }))
    end)
end)

describe("byte_after", function()
    local query = vim.treesitter.query.parse("markdown_inline", "(code_span) @c")

    --- The byte after the first code span of `src`, parsed from a buffer or a string.
    --- @param src string
    --- @param from_buffer boolean
    --- @return string
    local function after_code_span(src, from_buffer)
        local source = src
        if from_buffer then
            source = vim.api.nvim_create_buf(false, true)
            vim.api.nvim_buf_set_lines(source, 0, -1, false, vim.split(src, "\n", { plain = true }))
        end
        local tree = vim.treesitter.get_string_parser(src, "markdown_inline"):parse()[1]
        local _, node = query:iter_captures(tree:root(), src)()
        return ts.byte_after(node, source)
    end

    for _, case in ipairs {
        { "`a`b", "b" },
        { "`a`\nb", "\n" },
        { "`a`", "" },
    } do
        for _, from_buffer in ipairs { true, false } do
            it(("is %q after %q from a %s"):format(case[2], case[1], from_buffer and "buffer" or "string"), function()
                assert.are.equal(case[2], after_code_span(case[1], from_buffer))
            end)
        end
    end
end)

describe("find_in_code_fences", function()
    -- No filetype: ftplugin/markdown.lua needs plugins the harness lacks.
    local function markdown(lines)
        local buf = vim.api.nvim_create_buf(false, true)
        vim.api.nvim_buf_set_lines(buf, 0, -1, false, lines)
        return buf
    end

    it("finds a whole word in a fence only", function()
        local buf = markdown { "x max", "```lua", "max x", "```" }
        assert.same({ 2, 4, 2, 5 }, ts.find_in_code_fences(buf, "x", buf))
    end)

    it("uses the 'iskeyword' of the keyword buffer", function()
        local buf = markdown { "```typst", "x-cited-rule cited-rule", "```" }
        local keyword_buf = vim.api.nvim_create_buf(false, true)
        vim.bo[keyword_buf].iskeyword = "@,48-57,_,-"
        assert.same({ 1, 13, 1, 23 }, ts.find_in_code_fences(buf, "cited-rule", keyword_buf))
    end)

    it("gives nil for prose-only markdown", function()
        local buf = markdown { "cited-rule is a term" }
        assert.is_nil(ts.find_in_code_fences(buf, "cited-rule", buf))
    end)
end)
