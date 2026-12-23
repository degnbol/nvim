--- blink.cmp source for sioyek config files: option names in prefs files,
--- command names in keys files and in the values of command options.
local util = require "utils/init"

local Kind = vim.lsp.protocol.CompletionItemKind

local dir = vim.fn.fnamemodify(debug.getinfo(1, "S").source:sub(2), ":h")

--- @class sioyek.Option
--- @field type string `bool`, `float`, `color3`, `macro`, `directive`, …
--- @field default? string default value in config file spelling
--- @field min? string lower bound of the value
--- @field max? string upper bound of the value
--- @field doc? string markdown

--- @class sioyek.Command
--- @field summary string human-readable name
--- @field doc? string markdown
--- @field keys? string[] default key bindings

--- @class sioyek.Data
--- @field options table<string, sioyek.Option>
--- @field commands table<string, sioyek.Command>

local M = {}

--- The commands that sioyek makes for each option (CommandManager), by name prefix.
local config_commands = {
    setconfig_ = "Set the option",
    setsaveconfig_ = "Set the option and save it",
    saveconfig_ = "Save the option",
    deleteconfig_ = "Delete the saved option",
}

--- The directives that define a user command.
local user_command_directives = {
    new_command = true,
    new_macro = true,
    new_js_command = true,
    new_async_js_command = true,
}

--- Markdown documentation of an option.
--- @param option sioyek.Option
--- @return string
local function option_doc(option)
    local head = { "`" .. option.type .. "`" }
    if option.default then head[#head + 1] = "default `" .. option.default .. "`" end
    if option.min then head[#head + 1] = ("range %s–%s"):format(option.min, option.max) end
    return table.concat(head, " · ") .. (option.doc and "\n\n" .. option.doc or "")
end

--- Markdown documentation of a command.
--- @param command sioyek.Command
--- @return string
local function command_doc(command)
    local parts = { command.summary }
    if command.doc then parts[#parts + 1] = command.doc end
    if command.keys then
        parts[#parts + 1] = "Default keys: " .. table.concat(vim.tbl_map(function(k) return "`" .. k .. "`" end, command.keys), " ")
    end
    return table.concat(parts, "\n\n")
end

--- A source that reads its items from sioyek.json next to this file.
function M.new()
    --- @type sioyek.Data
    local data = util.read_json(dir .. "/sioyek.json")
    local self = setmetatable({}, { __index = M })
    self.options = data.options
    self.option_items, self.command_items = {}, {}
    for name, option in pairs(data.options) do
        self.option_items[#self.option_items + 1] = {
            label = name,
            kind = option.type == "directive" and Kind.Keyword or Kind.Property,
            documentation = { kind = "markdown", value = option_doc(option) },
        }
    end
    local function add_command(name, doc)
        self.command_items[#self.command_items + 1] = {
            label = name,
            kind = Kind.Function,
            documentation = { kind = "markdown", value = doc },
        }
    end
    for name, command in pairs(data.commands) do
        add_command(name, command_doc(command))
    end
    for name, option in pairs(data.options) do
        if option.type ~= "directive" then
            local doc = option_doc(option)
            for prefix, summary in pairs(config_commands) do
                add_command(prefix .. name, ("%s `%s`\n\n%s"):format(summary, name, doc))
            end
            if option.type == "bool" then
                add_command("toggleconfig_" .. name, ("Toggle the option `%s`\n\n%s"):format(name, doc))
            end
        end
    end
    return self
end

--- Commands that a prefs file defines with `new_command`, `new_macro`,
--- `new_js_command` or `new_async_js_command`.
--- @param lines string[] lines of a prefs file
--- @return lsp.CompletionItem[]
function M.user_command_items(lines)
    local items = {}
    for _, line in ipairs(lines) do
        local directive, name, value = line:match("^%s*(%S+)%s+(_[%w_]*)%s*(.*)")
        if user_command_directives[directive] then
            items[#items + 1] = {
                label = name,
                kind = Kind.Function,
                documentation = { kind = "markdown", value = ("`%s`\n\n```\n%s\n```"):format(directive, value) },
            }
        end
    end
    return items
end

--- The lines of the prefs file that defines the user commands of a buffer:
--- the buffer itself if it is a prefs file, else `prefs_user.config` next to it.
--- @param bufnr integer
--- @return string[]
local function prefs_lines(bufnr)
    local path = vim.api.nvim_buf_get_name(bufnr)
    if vim.fs.basename(path):match("^prefs") then
        return vim.api.nvim_buf_get_lines(bufnr, 0, -1, false)
    end
    local prefs = vim.fs.joinpath(vim.fs.dirname(path), "prefs_user.config")
    return vim.fn.filereadable(prefs) == 1 and vim.fn.readfile(prefs) or {}
end

--- What to complete at the end of a line of a sioyek config file.
--- @param before string the line up to the cursor
--- @param is_keys boolean whether the file is a keys file, else a prefs file
--- @param options table<string, sioyek.Option>
--- @return "option"|"command"|nil
function M.context(before, is_keys, options)
    -- sioyek reads only a `#` in the first column as a comment.
    if before:match("^#") then return nil end
    -- A keys line: `command1;command2 keys`.
    local function keys_line(line)
        return line:match("^%s*[%w_;]*$") and "command" or nil
    end
    if is_keys then return keys_line(before) end
    local name, value = before:match("^%s*([%w_]+)%s+(.*)$")
    if not name then
        return before:match("^%s*[%w_]*$") and "option" or nil
    end
    local option = options[name]
    if name == "keymap" then
        return keys_line(value)
    elseif name == "new_macro" then
        value = value:match("^_[%w_]*%s+(.*)$")
        if not value then return nil end
    elseif not option or option.type ~= "macro" then
        return nil
    end
    -- The command being typed: after the last `;`, not inside its arguments.
    return value:match("[%w_]*$") == value:match("[^;]*$") and "command" or nil
end

function M:get_completions(ctx, callback)
    local before = ctx.line:sub(1, ctx.cursor[2])
    local is_keys = vim.fs.basename(vim.api.nvim_buf_get_name(ctx.bufnr)):match("^keys") ~= nil
    local kind = M.context(before, is_keys, self.options)
    local items = {}
    if kind == "option" then
        items = self.option_items
    elseif kind == "command" then
        items = vim.list_extend(M.user_command_items(prefs_lines(ctx.bufnr)), self.command_items)
    end
    callback { is_incomplete_forward = false, is_incomplete_backward = false, items = items }
end

return M
