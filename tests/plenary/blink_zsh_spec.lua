---@diagnostic disable: undefined-global
-- Tests for lua/completion/zsh/blink_zsh.lua: the blink source of zsh completions.

local blink_zsh = require("completion.zsh.blink_zsh")

describe("completion.zsh.blink_zsh.parse", function()
    it("splits descriptions, drops duplicates and empty lines, ranks by length", function()
        assert.are.same({
            { label = "run", documentation = "run a command", sortText = "003run" },
            { label = "cargo", sortText = "005cargo" },
        }, blink_zsh.parse({ "run -- run a command", "run", "cargo", "" }))
    end)

    it("strips \\r line ends", function()
        assert.are.same({ { label = "ls", documentation = "list", sortText = "002ls" } },
            blink_zsh.parse({ "ls -- list\r", "\r" }))
    end)

    it("gives no documentation for an empty description", function()
        assert.are.same({ { label = "--pretty=full", sortText = "013--pretty=full" } },
            blink_zsh.parse({ "--pretty=full -- " }))
    end)
end)

describe("completion.zsh.blink_zsh:get_completions", function()
    local dir, cwd

    before_each(function()
        cwd = vim.fn.getcwd()
        dir = vim.fn.tempname()
        vim.fn.mkdir(dir .. "/src", "p")
        vim.cmd.cd(dir)
    end)
    after_each(function()
        vim.cmd.cd(cwd)
        vim.fs.rm(dir, { recursive = true, force = true })
    end)

    it("replaces the whole word before the cursor, $ and / included", function()
        local line = "ls $PWD/sr"
        local response
        blink_zsh.new():get_completions({ line = line, cursor = { 1, #line } }, function(r) response = r end)
        assert.is_true(vim.wait(5000, function() return response ~= nil end))
        assert.are.same({ "$PWD/src/" }, vim.tbl_map(function(item) return item.label end, response.items))
        assert.are.same({
            range = { start = { line = 0, character = 3 }, ["end"] = { line = 0, character = #line } },
            newText = "$PWD/src/",
        }, response.items[1].textEdit)
        assert.is_true(response.is_incomplete_forward)
        assert.is_true(response.is_incomplete_backward)
    end)
end)
