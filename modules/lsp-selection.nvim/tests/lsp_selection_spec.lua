---@diagnostic disable: undefined-global
local selection = require "lsp-selection"

--- Start an in-process server on the current buffer that answers hover and
--- definition on the next event loop iteration, as a server process would,
--- and records the params of each request.
--- @param name string
--- @param experimental table|nil server_capabilities.experimental
--- @param location lsp.Location|nil the definition reply
--- @return table<string, table> received params by method
local function stub_server(name, experimental, location)
    local received = {}
    local replies = {
        initialize = {
            capabilities = { hoverProvider = true, definitionProvider = true, experimental = experimental },
        },
        ["textDocument/hover"] = { contents = { kind = "plaintext", value = name } },
        ["textDocument/definition"] = location,
    }
    local function cmd(dispatchers)
        local id = 0
        local closing = false
        return {
            request = function(method, params, callback)
                id = id + 1
                local request_id = id
                received[method] = params
                vim.schedule(function() callback(nil, replies[method], request_id) end)
                return true, request_id
            end,
            notify = function(method)
                if method == "exit" then
                    closing = true
                    dispatchers.on_exit(0, 0)
                end
                return true
            end,
            is_closing = function() return closing end,
            terminate = function()
                closing = true
                dispatchers.on_exit(0, 15)
            end,
        }
    end
    local client_id = assert(vim.lsp.start({ name = name, cmd = cmd }, { bufnr = 0 }))
    assert(vim.wait(1000, function() return vim.lsp.get_client_by_id(client_id).initialized end))
    return received
end

--- The lines of the first floating window, once one opens.
--- @return string[]
local function float_lines()
    local float
    assert(vim.wait(1000, function()
        float = vim.iter(vim.api.nvim_list_wins()):find(function(win)
            return vim.api.nvim_win_get_config(win).relative ~= ""
        end)
        return float ~= nil
    end), "no float")
    return vim.api.nvim_buf_get_lines(vim.api.nvim_win_get_buf(float), 0, -1, false)
end

--- Close all floating windows, so that the next hover opens a new float
--- instead of entering the open one.
local function close_floats()
    for _, win in ipairs(vim.api.nvim_list_wins()) do
        if vim.api.nvim_win_get_config(win).relative ~= "" then vim.api.nvim_win_close(win, true) end
    end
end

describe("lsp-selection.with_selection", function()
    local path
    before_each(function()
        -- Resolved, as the buffer name is (/var is a symlink on macOS).
        path = assert(vim.uv.fs_realpath(vim.fs.dirname(vim.fn.tempname()))) .. "/a.txt"
        vim.cmd.edit(path)
        -- "é" is 2 bytes and 1 UTF-16 code unit.
        vim.api.nvim_buf_set_lines(0, 0, -1, false, { "aé b", "xyz" })
    end)
    after_each(function()
        vim.api.nvim_feedkeys(vim.keycode "<Esc>", "nx", false)
        for _, client in ipairs(vim.lsp.get_clients()) do client:stop(true) end
        vim.wait(1000, function() return #vim.lsp.get_clients() == 0 end)
        close_floats()
        vim.cmd "bwipeout!"
    end)

    it("gives core hover's request the selection for a hoverRange server only", function()
        local ranged = stub_server("ranged", { hoverRange = true })
        local plain = stub_server("plain")
        vim.api.nvim_feedkeys("0vl", "nx", false)
        selection.with_selection(vim.lsp.buf.hover)
        assert.are.equal("n", vim.api.nvim_get_mode().mode)
        assert.are.same({ start = { line = 0, character = 0 }, ["end"] = { line = 0, character = 2 } },
            ranged["textDocument/hover"].position)
        assert.are.same({ line = 0, character = 1 }, plain["textDocument/hover"].position)
        -- Core shows the replies: the cursor position check passed.
        local lines = table.concat(float_lines(), "\n")
        assert.is_truthy(lines:find "ranged" and lines:find "plain", lines)
    end)

    it("passes the selection to fn", function()
        vim.api.nvim_feedkeys("0lvj", "nx", false)
        local range
        selection.with_selection(function(r) range = r end)
        -- The selection ends on "y" of line 2, byte 1 (0-indexed): the end is byte 2.
        assert.are.same({ 0, 1, 1, 2 }, { range[1], range[2], range[3], range[4] })
        assert.are.equal(vim.api.nvim_get_current_buf(), range.buf)
    end)

    it("restores the requests of later calls", function()
        local ranged = stub_server("ranged", { hoverRange = true })
        vim.api.nvim_feedkeys("0vl", "nx", false)
        selection.with_selection(function() end)
        vim.lsp.buf.hover()
        assert.are.same({ line = 0, character = 1 }, ranged["textDocument/hover"].position)
    end)

    it("restores the requests after an error and raises it", function()
        local ranged = stub_server("ranged", { hoverRange = true })
        vim.api.nvim_feedkeys("0vl", "nx", false)
        local ok, err = pcall(selection.with_selection, function() error "boom" end)
        assert.is_false(ok)
        assert.is_truthy(tostring(err):find "boom")
        vim.lsp.buf.hover()
        assert.are.same({ line = 0, character = 1 }, ranged["textDocument/hover"].position)
    end)


    it("sends the selection of v, v$, V and CTRL-V", function()
        local ranged = stub_server("ranged", { hoverRange = true })
        local cases = {
            { keys = "gg0lvl", range = { start = { line = 0, character = 1 }, ["end"] = { line = 0, character = 3 } } },
            { keys = "gg0lvj$", range = { start = { line = 0, character = 1 }, ["end"] = { line = 1, character = 3 } } },
            { keys = "gg0lVj", range = { start = { line = 0, character = 0 }, ["end"] = { line = 1, character = 3 } } },
            { keys = "gg0l\22jl", range = { start = { line = 0, character = 1 }, ["end"] = { line = 1, character = 3 } } },
        }
        for _, case in ipairs(cases) do
            vim.api.nvim_feedkeys(case.keys, "nx", false)
            selection.with_selection(vim.lsp.buf.hover)
            assert.are.same(case.range, ranged["textDocument/hover"].position, case.keys)
            float_lines()
            close_floats()
        end
    end)

    it("shows the hover of a v$ selection", function()
        stub_server("ranged", { hoverRange = true })
        vim.api.nvim_feedkeys("gg0vj$", "nx", false)
        selection.with_selection(vim.lsp.buf.hover)
        assert.are.same({ "ranged" }, float_lines())
    end)

    it("gives core definition's request the selection for a definitionRange server only", function()
        local uri = vim.uri_from_fname(path)
        local ranged = stub_server("ranged", { definitionRange = true },
            { uri = uri, range = { start = { line = 1, character = 2 }, ["end"] = { line = 1, character = 3 } } })
        local hover_only = stub_server("hover_only", { hoverRange = true })
        vim.api.nvim_feedkeys("0vl", "nx", false)
        selection.with_selection(vim.lsp.buf.definition)
        assert(vim.wait(1000, function() return vim.api.nvim_win_get_cursor(0)[1] == 2 end), "no jump")
        assert.are.same({ 2, 2 }, vim.api.nvim_win_get_cursor(0))
        assert.are.equal("n", vim.api.nvim_get_mode().mode)
        assert.are.same({ start = { line = 0, character = 0 }, ["end"] = { line = 0, character = 2 } },
            ranged["textDocument/definition"].position)
        assert.are.same({ line = 0, character = 1 }, hover_only["textDocument/definition"].position)
    end)
end)
