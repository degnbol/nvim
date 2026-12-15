---@diagnostic disable: undefined-global
require "autocmds/commentstring"

-- get_option sources ftplugins only with `:filetype plugin on`.
vim.cmd "filetype plugin on"
-- The aliases that plugin/treesitter.lua and nvim-treesitter register.
vim.treesitter.language.register("typst", { "typc", "typ" })

describe("typst filetype aliases", function()
    it("have typst's commentstring", function()
        local typst = vim.filetype.get_option("typst", "commentstring")
        assert.are.equal(typst, vim.filetype.get_option("typc", "commentstring"))
        assert.are.equal(typst, vim.filetype.get_option("typ", "commentstring"))
    end)

    it("do not change what gc inserts in typst", function()
        vim.cmd.enew()
        vim.api.nvim_buf_set_lines(0, 0, -1, false, { "= H" })
        vim.bo.filetype = "typst"
        vim.treesitter.get_parser(0):parse(true)
        vim.cmd.normal "gcc"
        assert.are.equal("// = H", vim.api.nvim_get_current_line())
    end)
end)

describe("commentstring fallback", function()
    it("is set in an entered buffer without a commentstring", function()
        vim.cmd.enew()
        assert.are.equal("#%s", vim.bo.commentstring)
    end)

    it("is set when the filetype changes to one without a commentstring", function()
        vim.cmd.enew()
        vim.bo.filetype = "lua"
        vim.bo.filetype = "commentstring_spec_unknown"
        assert.are.equal("#%s", vim.bo.commentstring)
    end)

    it("does not replace a filetype's commentstring", function()
        vim.cmd.enew()
        vim.bo.filetype = "lua"
        assert.are.equal("-- %s", vim.bo.commentstring)
    end)

    it("is not a filetype's commentstring", function()
        assert.are.equal("", vim.filetype.get_option("commentstring_spec_unknown", "commentstring"))
    end)
end)
