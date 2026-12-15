-- Helpers for async functions run by vim.async.run.
local async = vim.async

local M = {}

--- Run a command and wait for it to exit.
--- @async
--- @param cmd string[]
--- @param opts vim.SystemOpts|nil see `vim.system`
--- @return vim.SystemCompleted result
function M.system(cmd, opts)
    local result = async.await(3, vim.system, cmd, opts)
    -- vim.system calls back in a fast context, where most of the API is not allowed.
    async.await(1, vim.schedule)
    return result
end

--- Share runs of an async function: a call with the key of a run that has not yet
--- finished waits for that run, and returns its result or raises its error.
--- @param fn async fun(key: string): any
--- @return async fun(key: string): any
function M.shared(fn)
    --- @type table<string, vim.async.Task>
    local running = {}
    return function(key)
        local task = running[key]
        if not task then
            -- Detached: the run belongs to no caller, so closing one caller does not end it.
            task = async.run(fn, key):detach()
            running[key] = task
            -- Runs at once if the run already finished.
            task:on_complete(function() running[key] = nil end)
        end
        return async.await(task)
    end
end

return M
