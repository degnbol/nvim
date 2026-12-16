local M = {}

function M.set(name, val)
    vim.api.nvim_set_hl(0, name, val)
end

function M.setfg(name, color)
    M.set(name, { fg = color })
end

function M.setbg(name, color)
    M.set(name, { bg = color })
end

function M.fgbg(name, fgcol, bgcol)
    M.set(name, { fg = fgcol, bg = bgcol })
end

function M.link(name, linkto)
    M.set(name, { link = linkto })
end

function M.def(name, linkto)
    M.set(name, { link = linkto, default = true })
end

function M.rev(name)
    M.set(name, { reverse = true })
end

function M.get(name)
    return vim.api.nvim_get_hl(0, { name = name, link = false })
end

---Get the foreground color of a highlight group, links resolved.
---@param name string group name.
---@return integer|nil rgb 24-bit colour (0xRRGGBB), nil if unset
function M.fg(name)
    return vim.api.nvim_get_hl(0, { name = name, link = false })['fg']
end

---Get the background color of a highlight group, links resolved.
---@param name string group name.
---@return integer|nil rgb 24-bit colour (0xRRGGBB), nil if unset
function M.bg(name)
    return vim.api.nvim_get_hl(0, { name = name, link = false })['bg']
end

-- update subset of settings for a highlight group instead of replacing them all
function M.mod(name, val)
    M.set(name, vim.tbl_extend("force", val, { update = true }))
end

function M.clear(name)
    vim.api.nvim_set_hl(0, name, {})
end

function M.hide(name)
    vim.api.nvim_set_hl(0, name, { fg = "bg" })
end

---Get the hex string for a foreground color of a highlight group.
---https://vi.stackexchange.com/questions/20753/getting-an-rgb-color-from-highlight-group
---@param name string
---@return string
function M.hex_fg(name)
    return vim.fn.synIDattr(vim.fn.synIDtrans(vim.fn.hlID(name)), "fg#")
end
---Get the hex string for a background color of a highlight group.
---https://vi.stackexchange.com/questions/20753/getting-an-rgb-color-from-highlight-group
---@param name string
---@return string
function M.hex_bg(name)
    return vim.fn.synIDattr(vim.fn.synIDtrans(vim.fn.hlID(name)), "bg#")
end
---Get the hex string for a special color of a highlight group.
---https://vi.stackexchange.com/questions/20753/getting-an-rgb-color-from-highlight-group
---@param name string
---@return string
function M.hex_sp(name)
    return vim.fn.synIDattr(vim.fn.synIDtrans(vim.fn.hlID(name)), "sp#")
end

---Captures that set no colour: spell checking and conceal.
local NON_COLOUR_CAPTURES = { spell = true, nospell = true, conceal = true, noconceal = true }

---@class HlStackItem
---@field hl_group string
---@field priority integer extmark priority the buffer draws it with
---@field range Range4 0-based, end exclusive
---@field lang? string treesitter language, nil for a semantic token

---The semantic-token and treesitter highlight groups at a position, in the
---order the buffer combines them: by priority, then in `vim.inspect_pos`
---order. Captures without a highlight group (`_` prefix) and captures for
---spell checking and conceal are left out.
---@param buf integer
---@param row integer 0-based
---@param col integer 0-based byte column
---@return HlStackItem[] stack lowest priority first
function M.stack_at(buf, row, col)
    local pos = vim.inspect_pos(buf, row, col, { syntax = false, extmarks = false })
    local stack = {} ---@type HlStackItem[]
    for _, item in ipairs(pos.treesitter) do
        if not NON_COLOUR_CAPTURES[item.capture] and not vim.startswith(item.capture, "_") then
            local metadata = item.metadata
            stack[#stack + 1] = {
                hl_group = item.hl_group,
                -- `#set! priority` metadata, read as the treesitter highlighter reads it.
                priority = tonumber(metadata.priority or metadata[item.id] and metadata[item.id].priority)
                    or vim.hl.priorities.treesitter,
                range = { item.row, item.col, item.end_row, item.end_col },
                lang = item.lang,
            }
        end
    end
    for _, item in ipairs(pos.semantic_tokens) do
        stack[#stack + 1] = {
            hl_group = item.hl_group,
            priority = item.opts.priority,
            range = { item.row, item.col, item.end_row, item.end_col },
        }
    end
    local order = {} ---@type table<HlStackItem, integer>
    for i, item in ipairs(stack) do order[item] = i end
    table.sort(stack, function(a, b)
        if a.priority ~= b.priority then return a.priority < b.priority end
        return order[a] < order[b]
    end)
    return stack
end

local UNDERLINE_STYLES = { "underline", "undercurl", "underdouble", "underdotted", "underdashed" }
local FLAGS = { "bold", "standout", "strikethrough", "italic", "reverse", "altfont",
    "nocombine", "dim", "blink", "conceal", "overline", unpack(UNDERLINE_STYLES) }
local COLOURS = { "fg", "bg", "sp", "ctermfg", "ctermbg", "blend" }

---The flags set in highlight attributes.
---@param attrs table `nvim_get_hl` attributes or their `cterm` table
---@return table<string, true> flags
local function flags_of(attrs)
    local flags = {}
    for _, flag in ipairs(FLAGS) do flags[flag] = attrs[flag] or nil end
    return flags
end

---Flags of a higher layer combined onto those of a lower one, as
---`hl_combine_ae` and `hl_combine_attr` in src/nvim/highlight.c combine them.
---@param lower table<string, true>
---@param higher table<string, true>
---@return table<string, true> flags
local function combine_flags(lower, higher)
    if higher.nocombine then return higher end
    local combined = vim.deepcopy(lower)
    if vim.iter(UNDERLINE_STYLES):any(function(style) return higher[style] end) then
        for _, style in ipairs(UNDERLINE_STYLES) do combined[style] = nil end
    end
    return vim.tbl_extend("force", combined, higher)
end

---The attributes highlight groups give when drawn on top of each other, as
---`hl_combine_attr` in src/nvim/highlight.c combines them: links followed, a
---set colour or blend overrides, flags are OR'ed except that a later underline
---style replaces an earlier one and a nocombine group replaces all earlier
---flags. Fonts and URLs are left out.
---@param groups string[] lowest first
---@return vim.api.keyset.highlight attrs
function M.resolve(groups)
    local attrs, flags, cterm_flags = {}, {}, {}
    for _, group in ipairs(groups) do
        local group_attrs = M.get(group)
        for _, key in ipairs(COLOURS) do
            if group_attrs[key] then attrs[key] = group_attrs[key] end
        end
        flags = combine_flags(flags, flags_of(group_attrs))
        cterm_flags = combine_flags(cterm_flags, flags_of(group_attrs.cterm or {}))
    end
    attrs = vim.tbl_extend("error", attrs, flags)
    if next(cterm_flags) then attrs.cterm = cterm_flags end
    return attrs
end

---The normal group of a window, as 'winhighlight' maps it: NormalFloat for a
---float, Normal otherwise. Drawn on top of the global Normal. NormalNC and
---highlight namespaces (`nvim_win_set_hl_ns`) are not considered.
---@param win integer
---@return string group
function M.window_normal(win)
    local mapped = {} ---@type table<string, string>
    for from, to in vim.wo[win].winhighlight:gmatch("([^,:]+):([^,]+)") do mapped[from] = to end
    if vim.api.nvim_win_get_config(win).relative ~= "" then
        return mapped.NormalFloat or mapped.Normal or "NormalFloat"
    end
    return mapped.Normal or "Normal"
end

---Run callback now and again after every colorscheme change.
---Use for plugin/filetype highlight overrides that must persist.
---@param callback function
---@return integer autocmd id
function M.onColorScheme(callback)
    callback()
    return vim.api.nvim_create_autocmd("ColorScheme", {
        pattern = "*",
        group = vim.api.nvim_create_augroup("onColorScheme", { clear = false }),
        callback = callback
    })
end

return M
