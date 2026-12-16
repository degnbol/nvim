---@diagnostic disable: undefined-global
local hover_name = require "lsp_hover_name"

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

---A markdown buffer shown in the current (normal) window.
---@param lines string[]
---@return integer buf
---@return integer win
local function shown_markdown(lines)
    local buf = highlighted_buf("markdown", lines)
    vim.api.nvim_win_set_buf(0, buf)
    return buf, vim.api.nvim_get_current_win()
end

local SRC_LINES = { "function f(citedRule?: string) {}" }
-- A position on citedRule in SRC_LINES.
local SRC_NAME = { 0, 12 }

local FLOAT_LINES = {
    "Prose citedRule",
    "```typescript",
    "(parameter) citedRule: string | undefined",
    "```",
}
-- citedRule in the fence of FLOAT_LINES.
local FLOAT_NAME = { 2, 12, 2, 21 }

local PARAM = { fg = 0x00aa00, ctermfg = 2, italic = true, underline = true }
local LABEL = { fg = 0xaa0000, bg = 0x330000, sp = 0x0000aa, bold = true }
local FENCE_BG = 0x101010

local function set_colours()
    vim.api.nvim_set_hl(0, "Normal", { fg = 0xdddddd, bg = 0x000000 })
    vim.api.nvim_set_hl(0, "@variable.parameter", PARAM)
    vim.api.nvim_set_hl(0, "@label", LABEL)
    vim.api.nvim_set_hl(0, "@markup.raw.block", { bg = FENCE_BG })
end

---The extmarks that colour_name set in buf.
---@param buf integer
---@return vim.api.keyset.get_extmark_item[]
local function name_marks(buf)
    local ns = vim.api.nvim_get_namespaces()["lsp_hover_name"]
    if not ns then return {} end
    return vim.api.nvim_buf_get_extmarks(buf, ns, 0, -1, { details = true })
end

describe("colour_name", function()
    local src
    before_each(function()
        set_colours()
        src = highlighted_buf("typescript", SRC_LINES)
    end)

    it("replaces the float's highlight of the name with the source's", function()
        local float, win = shown_markdown(FLOAT_LINES)
        assert.is_true(hover_name.colour_name(win, src, unpack(SRC_NAME)))
        local marks = name_marks(float)
        assert.equal(1, #marks)
        local _, row, col, details = unpack(marks[1])
        assert.same(FLOAT_NAME, { row, col, details.end_row, details.end_col })
        local attrs = vim.api.nvim_get_hl(0, { name = details.hl_group })
        assert.equal(PARAM.fg, attrs.fg)
        assert.equal(PARAM.fg, attrs.sp)
        assert.equal(FENCE_BG, attrs.bg)
        assert.is_true(attrs.nocombine)
        assert.is_true(attrs.italic)
        assert.is_true(attrs.underline)
    end)

    it("leaves no attribute of the float's highlight on the screen", function()
        local _, win = shown_markdown(FLOAT_LINES)
        hover_name.colour_name(win, src, unpack(SRC_NAME))
        vim.cmd.redraw()
        local pos = vim.fn.screenpos(win, FLOAT_NAME[1] + 1, FLOAT_NAME[2] + 1)
        local _, cell = unpack(vim.api.nvim__inspect_cell(1, pos.row - 1, pos.col - 1))
        assert.is_nil(cell.bold)
        assert.equal(PARAM.fg, cell.foreground)
        assert.equal(FENCE_BG, cell.background)
    end)

    it("gives false without a name in a fence", function()
        local float, win = shown_markdown { "Prose citedRule" }
        assert.is_false(hover_name.colour_name(win, src, unpack(SRC_NAME)))
        assert.same({}, name_marks(float))
    end)

    it("gives false for a position without highlight", function()
        local float, win = shown_markdown(FLOAT_LINES)
        assert.is_false(hover_name.colour_name(win, src, 0, 8))
        assert.same({}, name_marks(float))
    end)

    it("defines its group again after hi clear", function()
        local float, win = shown_markdown(FLOAT_LINES)
        hover_name.colour_name(win, src, unpack(SRC_NAME))
        vim.cmd.highlight "clear"
        set_colours()
        hover_name.colour_name(win, src, unpack(SRC_NAME))
        local _, _, _, details = unpack(name_marks(float)[1])
        assert.is_not.same({}, vim.api.nvim_get_hl(0, { name = details.hl_group }))
    end)
end)

describe("setup", function()
    vim.cmd.syntax "on" -- open_floating_preview styles markdown only with it
    -- The float gets filetype markdown; ftplugin/markdown.lua needs plugins the harness lacks.
    vim.cmd "filetype plugin off"
    hover_name.setup()
    local src_win = vim.api.nvim_get_current_win()

    ---Open a hover float from the source buffer, with the cursor on the name.
    ---@return integer float_buf
    ---@return integer float_win
    local function hover()
        vim.api.nvim_set_current_win(src_win)
        local src = highlighted_buf("typescript", SRC_LINES)
        vim.api.nvim_win_set_buf(src_win, src)
        vim.api.nvim_win_set_cursor(src_win, { SRC_NAME[1] + 1, SRC_NAME[2] })
        return vim.lsp.util.open_floating_preview(FLOAT_LINES, "markdown", { focus_id = "textDocument/hover" })
    end

    before_each(set_colours)

    it("colours the name in a hover float", function()
        local float_buf, float_win = hover()
        assert.equal(1, #name_marks(float_buf))
        vim.api.nvim_win_close(float_win, true)
    end)

    it("does not colour again when the call focuses the open float", function()
        local float_buf, float_win = hover()
        vim.api.nvim_buf_clear_namespace(float_buf, vim.api.nvim_get_namespaces()["lsp_hover_name"], 0, -1)
        vim.lsp.util.open_floating_preview(FLOAT_LINES, "markdown", { focus_id = "textDocument/hover" })
        assert.equal(float_win, vim.api.nvim_get_current_win())
        assert.same({}, name_marks(float_buf))
        vim.api.nvim_win_close(float_win, true)
    end)

    it("colours again on ColorScheme while the float is open", function()
        local float_buf, float_win = hover()
        vim.cmd.highlight "clear"
        set_colours()
        vim.cmd.doautocmd "ColorScheme"
        local _, _, _, details = unpack(name_marks(float_buf)[1])
        assert.is_not.same({}, vim.api.nvim_get_hl(0, { name = details.hl_group }))
        vim.api.nvim_win_close(float_win, true)
    end)

    it("removes its ColorScheme autocmd when the float closes", function()
        local _, float_win = hover()
        vim.api.nvim_win_close(float_win, true)
        local autocmds = vim.tbl_filter(function(autocmd) return autocmd.group_name == "lsp_hover_name" end,
            vim.api.nvim_get_autocmds { event = "ColorScheme" })
        assert.same({}, autocmds)
    end)
end)
