-- Colours the hovered name in an LSP hover float as the source buffer colours
-- it. Servers write pseudo-code in the float's code fence, e.g.
-- `(parameter) name: type`, which the fence language's parser misreads.

local hl = require "utils/highlights"
local tsu = require "utils/treesitter"

local M = {}

local ns = vim.api.nvim_create_namespace("lsp_hover_name")

---The range of the name a highlight stack is on: that of its semantic token,
---else that of its narrowest single-line capture.
---@param stack HlStackItem[]
---@return Range4|nil range nil when no item gives one
local function name_range(stack)
    local narrowest
    for _, item in ipairs(stack) do
        local range = item.range
        if not item.lang then return range end
        if range[1] == range[3] and (not narrowest or range[4] - range[2] < narrowest[4] - narrowest[2]) then
            narrowest = range
        end
    end
    return narrowest
end

---Colour the first match, in the code fences of a markdown float, of the name
---at a position of a source buffer, with the highlight the source buffer draws
---it with. This replaces all of the float's highlight of the name except its
---background and blend. Removes the colouring of an earlier call. A call after
---`:hi clear` restores the colour.
---A colour that neither the source nor the float sets (e.g. no bg in a
---transparent float) cannot override the float's highlight: nvim has no value
---for "unset" that overrides a lower highlight.
---@param float_win integer window of a markdown buffer
---@param src_buf integer
---@param row integer 0-based
---@param col integer 0-based byte column
---@return boolean coloured false when the position has no highlight or the name is in no fence
function M.colour_name(float_win, src_buf, row, col)
    local float_buf = vim.api.nvim_win_get_buf(float_win)
    vim.api.nvim_buf_clear_namespace(float_buf, ns, 0, -1)
    local src_stack = hl.stack_at(src_buf, row, col)
    local range = name_range(src_stack)
    if not range then return false end
    local name = vim.api.nvim_buf_get_text(src_buf, range[1], range[2], range[3], range[4], {})[1]
    local target = tsu.find_in_code_fences(float_buf, name, src_buf)
    if not target then return false end

    local float_normal = hl.window_normal(float_win)
    local float_stack = hl.stack_at(float_buf, target[1], target[2])
    local src_groups, float_groups = { "Normal" }, { "Normal", float_normal }
    for _, item in ipairs(src_stack) do src_groups[#src_groups + 1] = item.hl_group end
    for _, item in ipairs(float_stack) do
        if item.lang == "markdown" then float_groups[#float_groups + 1] = item.hl_group end
    end
    local float_attrs = hl.resolve(float_groups)
    local attrs = hl.resolve(src_groups)
    attrs.fg = attrs.fg or hl.resolve({ float_normal }).fg
    attrs.sp = attrs.sp or attrs.fg
    attrs.bg, attrs.ctermbg, attrs.blend = float_attrs.bg, float_attrs.ctermbg, float_attrs.blend
    attrs.nocombine = true
    attrs.cterm = vim.tbl_extend("force", attrs.cterm or {}, { nocombine = true })

    vim.api.nvim_set_hl(0, "LspHoverName", attrs)
    local top = vim.iter(float_stack):fold(0, function(acc, item) return math.max(acc, item.priority) end)
    vim.api.nvim_buf_set_extmark(float_buf, ns, target[1], target[2], {
        end_row = target[3],
        end_col = target[4],
        hl_group = "LspHoverName",
        priority = top + 1,
    })
    return true
end

---Colour the name in a hover float, and again on every ColorScheme until the
---float closes. Removes the ColorScheme autocmd of an earlier call.
---@param float_win integer
---@param src_buf integer
---@param row integer 0-based
---@param col integer 0-based byte column
local function colour_while_open(float_win, src_buf, row, col)
    local augroup = vim.api.nvim_create_augroup("lsp_hover_name", {})
    if not M.colour_name(float_win, src_buf, row, col) then return end
    vim.api.nvim_create_autocmd("ColorScheme", {
        group = augroup,
        callback = function() M.colour_name(float_win, src_buf, row, col) end,
    })
    vim.api.nvim_create_autocmd("WinClosed", {
        group = augroup,
        pattern = tostring(float_win),
        once = true,
        callback = function() vim.api.nvim_del_augroup_by_id(augroup) end,
    })
end

local open_floating_preview

---Colour the hovered name in every LSP hover float that opens from now on.
---Wraps `vim.lsp.util.open_floating_preview`; a second call does nothing.
function M.setup()
    if open_floating_preview then return end
    open_floating_preview = vim.lsp.util.open_floating_preview
    ---@diagnostic disable-next-line: duplicate-set-field
    vim.lsp.util.open_floating_preview = function(contents, syntax, opts)
        local src_win = vim.api.nvim_get_current_win()
        local src_buf = vim.api.nvim_get_current_buf()
        local cursor = vim.api.nvim_win_get_cursor(src_win)
        local float_buf, float_win = open_floating_preview(contents, syntax, opts)
        -- A changed window means open_floating_preview focused an existing float.
        if opts and opts.focus_id == "textDocument/hover" and vim.api.nvim_get_current_win() == src_win then
            colour_while_open(float_win, src_buf, cursor[1] - 1, cursor[2])
        end
        return float_buf, float_win
    end
end

return M
