---@diagnostic disable: undefined-global
local async = require("utils/async")
local vim_async = vim.async

describe("async.system", function()
    it("returns the result on the main loop", function()
        local result, fast = vim_async.run(function()
            local result = async.system({ "echo", "hi" }, { text = true })
            return result, vim.in_fast_event()
        end):wait()
        assert.are.equal("hi\n", result.stdout)
        assert.is_false(fast)
    end)
end)

describe("async.join", function()
    it("runs at most max at a time, waits for all, and drops errors", function()
        local n_active, n_peak, finished = 0, 0, {}
        local fns = vim.tbl_map(function(i)
            return function()
                n_active = n_active + 1
                n_peak = math.max(n_peak, n_active)
                vim_async.sleep(5)
                n_active = n_active - 1
                if i == 2 then error("boom", 0) end
                finished[i] = true
            end
        end, { 1, 2, 3, 4, 5 })
        vim_async.run(function() async.join(2, fns) end):wait(1000)
        assert.are.equal(2, n_peak)
        assert.are.same({ [1] = true, [3] = true, [4] = true, [5] = true }, finished)
    end)
end)

describe("async.shared", function()
    it("gives concurrent calls with one key one run", function()
        local n_runs = 0
        local shared = async.shared(function(key)
            n_runs = n_runs + 1
            vim_async.await(1, vim.schedule)
            return { key = key }
        end)
        local tasks = vim.tbl_map(function(key)
            return vim_async.run(function() return shared(key) end)
        end, { "a", "a", "b" })
        local results = vim.tbl_map(function(task) return task:wait() end, tasks)
        assert.are.equal(2, n_runs)
        assert.are.equal(results[1], results[2])
        assert.are.same({ key = "b" }, results[3])
    end)

    it("raises the run's error in every waiting call", function()
        local shared = async.shared(function()
            vim_async.await(1, vim.schedule)
            error("boom", 0)
        end)
        local tasks = { vim_async.run(function() return shared("k") end), vim_async.run(function() return shared("k") end) }
        for _, task in ipairs(tasks) do
            local ok, err = pcall(task.wait, task)
            assert.is_false(ok)
            assert.truthy(err:find("boom$"))
        end
    end)
end)
