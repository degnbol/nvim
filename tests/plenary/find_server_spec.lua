---@diagnostic disable: undefined-global
local SCRIPT = vim.fn.fnamemodify("scripts/find_server.lua", ":p")

--- Start a headless peer server with g:kitty_user_vars set.
--- @param vars table<string, string>
--- @param cwd string
--- @return integer chan RPC channel of the peer
--- @return string addr Address of the peer
local function start_peer(vars, cwd)
    local chan = vim.fn.jobstart({ vim.v.progpath, "--clean", "--headless", "--embed" }, { rpc = true, cwd = cwd })
    vim.rpcrequest(chan, "nvim_set_var", "kitty_user_vars", vars)
    return chan, vim.rpcrequest(chan, "nvim_get_vvar", "servername")
end

--- Run find_server.lua.
--- @param address string
--- @param agentic_id string
--- @param argv string[]
--- @param cwd string
--- @return string stdout
local function find_server(address, agentic_id, argv, cwd)
    local result = vim.system({ vim.v.progpath, "-l", SCRIPT, address, agentic_id, vim.json.encode(argv), cwd }):wait()
    assert.are.equal(0, result.code, result.stderr)
    return result.stdout
end

describe("find_server.lua", function()
    local cwd = vim.uv.fs_realpath(vim.uv.os_tmpdir()) --[[@as string]]
    -- Unique argv and session id, so no other server on the machine matches.
    local token = tostring(vim.uv.hrtime())
    local argv = { "nvim", "find_server_spec_" .. token }
    local agentic_id = "session-" .. token
    local chans = {}

    after_each(function()
        for _, chan in ipairs(chans) do
            vim.fn.jobstop(chan)
        end
        chans = {}
    end)

    it("prints an address that answers", function()
        local chan, addr = start_peer({}, cwd)
        table.insert(chans, chan)
        assert.are.equal(addr, find_server(addr, "", argv, cwd))
    end)

    it("finds a peer by argv and cwd when the address is dead", function()
        local chan, addr = start_peer({ nvim_argv = vim.json.encode(argv) }, cwd)
        table.insert(chans, chan)
        assert.are.equal(addr, find_server("/dead", "", argv, cwd))
    end)

    it("does not match a peer with another cwd", function()
        table.insert(chans, (start_peer({ nvim_argv = vim.json.encode(argv) }, "/")))
        assert.are.equal("", find_server("/dead", "", argv, cwd))
    end)

    it("finds a peer by agentic session id, not by argv", function()
        table.insert(chans, (start_peer({ nvim_argv = vim.json.encode(argv) }, cwd)))
        local chan, addr = start_peer({ agentic_session = agentic_id }, "/")
        table.insert(chans, chan)
        assert.are.equal(addr, find_server("/dead", agentic_id, argv, cwd))
    end)

    it("prints nothing without a match", function()
        assert.are.equal("", find_server("/dead", "", argv, cwd))
    end)
end)
