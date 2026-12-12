-- Print the address of a running Nvim server to reattach a UI to, or nothing.
--
-- Usage: nvim -l find_server.lua ADDRESS AGENTIC_ID ARGV_JSON CWD
--
--   ADDRESS     The server's last known address. Printed when a server answers
--               on it, also when that server has a UI.
--   AGENTIC_ID  The agentic.nvim session id of the server, or "".
--   ARGV_JSON   The server's v:argv without --embed, as a JSON list.
--   CWD         The server's working directory. Compared with the peer's current
--               global cwd, so a peer that ran :cd since does not match.
--
-- Else the script looks through the peer servers (serverlist()) that have no
-- UI, matched by the agentic session id when AGENTIC_ID is given, else by argv
-- and global working directory, as stored in its g:kitty_user_vars. The match
-- with the most recent user activity is printed.

local TIMEOUT_MS = 2000

local QUERY = [[luaeval('vim.json.encode({n_uis = #vim.api.nvim_list_uis(),
    cwd = vim.fn.getcwd(-1, -1), vars = vim.g.kitty_user_vars or vim.empty_dict()})')]]

local address, agentic_id, argv_json, cwd = unpack(_G.arg)

--- Start a query for the UI count, global working directory and
--- g:kitty_user_vars of a server. A subprocess, not sockconnect() and
--- rpcrequest(): those have no timeout and query one server at a time.
--- @param addr string Server address
--- @return vim.SystemObj
local function start_query(addr)
    return vim.system({ vim.v.progpath, "--server", addr, "--remote-expr", QUERY }, { text = true })
end

--- Wait for a server query and decode its result.
--- @param query vim.SystemObj
--- @return {n_uis: integer, cwd: string, vars: table<string, string>}|nil state nil when the server does not answer with JSON
local function wait_query(query)
    local result = query:wait(TIMEOUT_MS)
    if result.code ~= 0 then
        return nil
    end
    local ok, state = pcall(vim.json.decode, result.stdout)
    return ok and state or nil
end

--- @param path string
--- @return string
local function realpath(path) return vim.uv.fs_realpath(path) or path end

if address ~= "" and wait_query(start_query(address)) then
    io.stdout:write(address)
    return
end

local peers = vim.tbl_filter(function(server) return not server.own end, vim.fn.serverlist({ info = true }))
local queries = vim.tbl_map(function(server) return start_query(server.addr) end, peers)
local argv = vim.json.decode(argv_json)

--- Whether a server has no UI and matches AGENTIC_ID, else ARGV_JSON and CWD.
--- @param state {n_uis: integer, cwd: string, vars: table<string, string>}
--- @return boolean
local function matches(state)
    if state.n_uis > 0 then
        return false
    end
    if agentic_id ~= "" then
        return state.vars.agentic_session == agentic_id
    end
    local nvim_argv = state.vars.nvim_argv
    return nvim_argv ~= nil
        and vim.deep_equal(vim.json.decode(nvim_argv), argv)
        and realpath(state.cwd) == realpath(cwd)
end

local best
for i, server in ipairs(peers) do
    local state = wait_query(queries[i])
    if state and matches(state) and (not best or server.active > best.active) then
        best = server
    end
end
if best then
    io.stdout:write(best.addr)
end
