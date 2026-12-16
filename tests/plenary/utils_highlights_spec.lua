---@diagnostic disable: undefined-global
local hl = require "utils/highlights"

---A new listed buffer with treesitter highlighting.
---@param lang string
---@param lines string[]
---@return integer buf
local function highlighted_buf(lang, lines)
    local buf = vim.api.nvim_create_buf(true, false)
    vim.api.nvim_buf_set_lines(buf, 0, -1, false, lines)
    vim.treesitter.start(buf, lang)
    return buf
end

describe("stack_at", function()
    after_each(function()
        ---@diagnostic disable-next-line: param-type-mismatch nil restores the runtime query
        vim.treesitter.query.set("lua", "highlights", nil)
    end)

    it("orders by priority and skips spell and underscore captures", function()
        vim.treesitter.query.set("lua", "highlights", [[
(identifier) @function
((identifier) @variable (#set! priority 90))
(identifier) @_hidden
(identifier) @spell
]])
        local buf = highlighted_buf("lua", { "x = 1" })
        local stack = hl.stack_at(buf, 0, 0)
        assert.same({ "@variable.lua", "@function.lua" },
            vim.tbl_map(function(item) return item.hl_group end, stack))
        assert.same({ 90, 100 }, vim.tbl_map(function(item) return item.priority end, stack))
    end)

    it("puts a semantic token above treesitter groups", function()
        local buf = highlighted_buf("lua", { "local abc = 1" })
        local ns = vim.api.nvim_create_namespace("nvim.lsp.semantic_tokens:test")
        vim.api.nvim_buf_set_extmark(buf, ns, 0, 6,
            { end_col = 9, hl_group = "@lsp.type.variable", priority = 125 })
        local stack = hl.stack_at(buf, 0, 7)
        local top = stack[#stack]
        assert.equal("@lsp.type.variable", top.hl_group)
        assert.equal(125, top.priority)
        assert.same({ 0, 6, 0, 9 }, top.range)
        assert.is_nil(top.lang)
    end)
end)

describe("resolve", function()
    before_each(function()
        vim.api.nvim_set_hl(0, "TestLow", { fg = 1, bg = 3, bold = true, underline = true })
        vim.api.nvim_set_hl(0, "TestHigh", { fg = 2, italic = true, undercurl = true })
        vim.api.nvim_set_hl(0, "TestLink", { link = "TestHigh" })
        vim.api.nvim_set_hl(0, "TestReplace", { italic = true, nocombine = true })
    end)

    it("follows links, overrides set colours and ORs flags", function()
        local attrs = hl.resolve { "TestLow", "TestLink" }
        assert.equal(2, attrs.fg)
        assert.equal(3, attrs.bg)
        assert.is_true(attrs.bold)
        assert.is_true(attrs.italic)
    end)

    it("keeps only the later underline style", function()
        local attrs = hl.resolve { "TestLow", "TestHigh" }
        assert.is_true(attrs.undercurl)
        assert.is_nil(attrs.underline)
    end)

    it("lets a nocombine group replace earlier flags", function()
        local attrs = hl.resolve { "TestLow", "TestReplace" }
        assert.is_true(attrs.italic)
        assert.is_true(attrs.nocombine)
        assert.is_nil(attrs.bold)
        assert.is_nil(attrs.underline)
        assert.equal(1, attrs.fg)
    end)
end)

describe("window_normal", function()
    local buf = vim.api.nvim_create_buf(false, true)
    local function float()
        return vim.api.nvim_open_win(buf, false, { relative = "editor", row = 0, col = 0, width = 5, height = 1 })
    end

    it("gives Normal for a normal window and NormalFloat for a float", function()
        assert.equal("Normal", hl.window_normal(vim.api.nvim_get_current_win()))
        assert.equal("NormalFloat", hl.window_normal(float()))
    end)

    it("follows 'winhighlight', NormalFloat before Normal in a float", function()
        local win = float()
        vim.wo[win].winhighlight = "Normal:TestA"
        assert.equal("TestA", hl.window_normal(win))
        vim.wo[win].winhighlight = "Normal:TestA,NormalFloat:TestB"
        assert.equal("TestB", hl.window_normal(win))
    end)
end)
