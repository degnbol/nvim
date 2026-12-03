---@diagnostic disable: undefined-global
-- Tests for lua/completion/dictionary.lua: the word list of spell files.

local dictionary = require("completion.dictionary")

describe("completion.dictionary", function()
    local dir, first, second

    before_each(function()
        dir = vim.fn.tempname()
        vim.fn.mkdir(dir, "p")
        first = dir .. "/first.dic"
        second = dir .. "/second.add"
        vim.fn.writefile({ "alpha", "beta", "ab" }, first)
        vim.fn.writefile({ "beta", "gamma", "#delta", "epsilon/!", "kappas/S" }, second)
    end)
    after_each(function() vim.fs.rm(dir, { recursive = true, force = true }) end)

    it("loads unique words of 4+ characters in file order, skipping a missing file", function()
        assert.are.same({ "alpha", "beta", "gamma", "kappas" },
            dictionary.load({ first, dir .. "/missing.dic", second }))
    end)

    it("keeps score_offset 0 over repeated requests", function()
        local source = dictionary.new({ files = { first } })
        for _ = 1, 2 do
            source:get_completions({}, function(response)
                for _, item in ipairs(response.items) do
                    assert.are.equal(0, item.score_offset)
                    -- What blink's list:append does to the returned tables.
                    item.score_offset = item.score_offset - 100
                end
            end)
        end
    end)
end)
