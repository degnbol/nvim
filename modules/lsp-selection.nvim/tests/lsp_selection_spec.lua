---@diagnostic disable: undefined-global
local selection = require "lsp-selection"

--- Start an in-process server on the current buffer that answers hover and
--- definition and records the params of each request.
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
                received[method] = params
                callback(nil, replies[method], id)
                return true, id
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

--- Send `method` with `selection.params(method)` and wait for all replies.
--- @param method string
local function request(method)
    local done = false
    vim.lsp.buf_request_all(0, method, selection.params(method), function() done = true end)
    assert(vim.wait(1000, function() return done end), method .. ": no reply")
end

describe("lsp-selection", function()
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
        vim.cmd "bwipeout!"
    end)

    describe("params", function()
        it("gives a hoverRange server the selection and others the cursor", function()
            local ranged = stub_server("ranged", { hoverRange = true })
            local plain = stub_server("plain")
            vim.api.nvim_feedkeys("0vl", "nx", false)
            request "textDocument/hover"
            assert.are.same({ start = { line = 0, character = 0 }, ["end"] = { line = 0, character = 2 } },
                ranged["textDocument/hover"].position)
            assert.are.same({ line = 0, character = 1 }, plain["textDocument/hover"].position)
            assert.are.equal(vim.uri_from_fname(path), plain["textDocument/hover"].textDocument.uri)
        end)

        it("gives a definitionRange server the selection, not a hoverRange one", function()
            local ranged = stub_server("ranged", { definitionRange = true })
            local hover_only = stub_server("hover_only", { hoverRange = true })
            vim.api.nvim_feedkeys("0lvl", "nx", false)
            request "textDocument/definition"
            assert.are.same({ start = { line = 0, character = 1 }, ["end"] = { line = 0, character = 3 } },
                ranged["textDocument/definition"].position)
            assert.are.same({ line = 0, character = 2 }, hover_only["textDocument/definition"].position)
        end)

        it("ends a v$ selection and its cursor at the end of the line", function()
            local ranged = stub_server("ranged", { hoverRange = true })
            local plain = stub_server("plain")
            vim.api.nvim_feedkeys("0lvj$", "nx", false)
            request "textDocument/hover"
            assert.are.same({ start = { line = 0, character = 1 }, ["end"] = { line = 1, character = 3 } },
                ranged["textDocument/hover"].position)
            assert.are.same({ line = 1, character = 3 }, plain["textDocument/hover"].position)
        end)

        it("covers whole lines for V and first to last character for CTRL-V", function()
            local ranged = stub_server("ranged", { hoverRange = true })
            local cases = {
                { keys = "gg0lVj", range = { start = { line = 0, character = 0 }, ["end"] = { line = 1, character = 3 } } },
                { keys = "gg0l\22jl", range = { start = { line = 0, character = 1 }, ["end"] = { line = 1, character = 3 } } },
            }
            for _, case in ipairs(cases) do
                vim.api.nvim_feedkeys(case.keys, "nx", false)
                request "textDocument/hover"
                assert.are.same(case.range, ranged["textDocument/hover"].position, case.keys)
                vim.api.nvim_feedkeys(vim.keycode "<Esc>", "nx", false)
            end
        end)
    end)

    describe("definition", function()
        it("passes the locations of all servers to on_list", function()
            local uri = vim.uri_from_fname(path)
            local function location(line)
                return { uri = uri, range = { start = { line = line, character = 0 }, ["end"] = { line = line, character = 1 } } }
            end
            local ranged = stub_server("ranged", { definitionRange = true }, location(1))
            stub_server("plain", nil, location(0))
            vim.api.nvim_feedkeys("0vl", "nx", false)
            local what
            selection.definition(function(list) what = list end)
            assert(vim.wait(1000, function() return what ~= nil end), "on_list not called")
            local lnums = vim.iter(what.items):map(function(item) return item.lnum end):totable()
            table.sort(lnums)
            assert.are.same({ 1, 2 }, lnums)
            assert.are.equal("textDocument/definition", what.context.method)
            assert.are.same({ line = 0, character = 0 }, ranged["textDocument/definition"].position.start)
        end)

        it("jumps to a single location", function()
            local uri = vim.uri_from_fname(path)
            stub_server("ranged", { definitionRange = true },
                { uri = uri, range = { start = { line = 1, character = 2 }, ["end"] = { line = 1, character = 3 } } })
            vim.api.nvim_feedkeys("0vl", "nx", false)
            selection.definition()
            assert(vim.wait(1000, function() return vim.api.nvim_win_get_cursor(0)[1] == 2 end), "no jump")
            assert.are.same({ 2, 2 }, vim.api.nvim_win_get_cursor(0))
            assert.are.equal("n", vim.api.nvim_get_mode().mode)
            local tag = vim.fn.gettagstack().items[1]
            assert.are.equal("aé", tag.tagname)
            assert.are.same({ 1, 2 }, { tag.from[2], tag.from[3] })
        end)
    end)
end)
