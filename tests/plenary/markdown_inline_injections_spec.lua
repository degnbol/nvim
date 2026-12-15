---@diagnostic disable: undefined-global
-- Tests for queries/markdown_inline/injections.scm.

-- Registers #dollar-math?; plugin/* isn't reliably loaded before PlenaryBustedFile runs.
vim.cmd.source(vim.fn.getcwd() .. "/plugin/treesitter.lua")

--- Parse `src` as markdown and return the text of each region injected as latex.
--- @param src string
--- @return string[]
local function latex_injections(src)
    local buf = vim.api.nvim_create_buf(false, true)
    vim.api.nvim_buf_set_lines(buf, 0, -1, false, vim.split(src, "\n", { plain = true }))
    local parser = vim.treesitter.get_parser(buf, "markdown")
    parser:parse(true)
    local texts = {}
    parser:for_each_tree(function(tree, ltree)
        if ltree:lang() == "latex" then
            texts[#texts + 1] = vim.treesitter.get_node_text(tree:root(), buf)
        end
    end)
    vim.api.nvim_buf_delete(buf, { force = true })
    return texts
end

describe("markdown_inline latex injection", function()
    for _, case in ipairs {
        { "x $a + b$. y", "$a + b$" },
        { "x $ a + b $ y", "$ a + b $" },
        { "x $ a + b$ y", "$ a + b$" },
        { "x $a +b $ y", "$a +b $" },
        { "4$\\cdot$5", "$\\cdot$" },
        { "the $n$th", "$n$" },
        { "x $$a$$ y", "$$a$$" },
        { "x $a$", "$a$" },
    } do
        it("injects " .. case[1], function()
            assert.are.same({ case[2] }, latex_injections(case[1]))
        end)
    end

    for _, src in ipairs {
        "I'm weighing\n$XDG_RUNTIME_DIR or ~/.pi, so I'm considering a $TMPDIR-based\npath.",
        "costs $5 and $10",
        "$HOME and ${USER}",
        "$HOME or $(pwd)",
        "$HOME or $_x",
    } do
        it("does not inject " .. src, function()
            assert.are.same({}, latex_injections(src))
        end)
    end
end)
