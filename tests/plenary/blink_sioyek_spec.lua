---@diagnostic disable: undefined-global
local sioyek = require "completion.sioyek.blink_sioyek"

describe("blink_sioyek.context", function()
    local options = {
        super_fast_search = { type = "bool" },
        startup_commands = { type = "macro" },
        background_color = { type = "color3" },
        new_macro = { type = "directive" },
    }
    local cases = {
        -- before, is_keys, expected
        { "", false, "option" },
        { "super_f", false, "option" },
        { "# super_f", false, nil },
        { "super_fast_search ", false, nil },
        { "background_color 0", false, nil },
        { "startup_commands toggle_d", false, "command" },
        { "startup_commands toggle_dark_mode;goto", false, "command" },
        { 'startup_commands goto_page_with_page_number("1', false, nil },
        { "new_macro _x", false, nil },
        { "new_macro _x goto_t", false, "command" },
        { "unknown_option ", false, nil },
        { "keymap goto_t", false, "command" },
        { "keymap goto_toc g", false, nil },
        { "goto_t", true, "command" },
        { "toggle_dark_mode;goto", true, "command" },
        { "goto_toc g", true, nil },
        { "# goto", true, nil },
    }
    for _, case in ipairs(cases) do
        it(("%q in a %s file gives %s"):format(case[1], case[2] and "keys" or "prefs", tostring(case[3])), function()
            assert.are.equal(case[3], sioyek.context(case[1], case[2], options))
        end)
    end
end)

describe("blink_sioyek.user_command_items", function()
    it("lists the commands that new_* lines define", function()
        local labels = vim.tbl_map(function(item) return item.label end, sioyek.user_command_items {
            "new_command _echo echo hi",
            "new_macro _both toggle_dark_mode;goto_toc",
            "new_async_js_command _js file.js",
            "# new_command _commented x",
            "new_command not_underscored x",
        })
        assert.are.same({ "_echo", "_both", "_js" }, labels)
    end)
end)

describe("blink_sioyek get_completions", function()
    local dir = vim.fn.tempname()
    vim.fn.mkdir(dir)
    vim.fn.writefile({ "new_macro _mine goto_toc" }, dir .. "/prefs_user.config")

    --- Labels the source gives at the end of a line of a buffer named `name` in `dir`.
    --- @param name string file name
    --- @param line string
    --- @return table<string, true>
    local function labels(name, line)
        local buf = vim.api.nvim_create_buf(false, true)
        vim.api.nvim_buf_set_name(buf, dir .. "/" .. name)
        vim.api.nvim_buf_set_lines(buf, 0, -1, false, { line })
        local result
        sioyek.new():get_completions({ line = line, cursor = { 1, #line }, bufnr = buf }, function(r) result = r end)
        vim.api.nvim_buf_delete(buf, { force = true })
        local set = {}
        for _, item in ipairs(result.items) do set[item.label] = true end
        return set
    end

    it("completes options and commands from the generated data", function()
        assert.is_true(labels("prefs_user.config", "super_").super_fast_search)
        assert.is_true(labels("keys_user.config", "goto_").goto_toc)
    end)

    it("completes the commands that sioyek makes for each option", function()
        local commands = labels("keys_user.config", "toggleconfig_")
        assert.is_true(commands.toggleconfig_super_fast_search)
        assert.is_true(commands.setconfig_background_color)
        assert.is_nil(commands.toggleconfig_background_color)
        assert.is_nil(commands.setconfig_new_macro)
    end)

    it("completes the user commands of prefs_user.config in a keys file", function()
        assert.is_true(labels("keys_user.config", "_m")._mine)
    end)
end)
