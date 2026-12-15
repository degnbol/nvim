---@diagnostic disable: undefined-global
-- Tests for lua/completion/merge.lua: merge of identical blink items across sources.

local paths = require("utils.paths")

local blink_dir = vim.fn.stdpath("data") .. "/site/pack/core/opt/blink.cmp"
if not paths.is_dir(blink_dir) then
    pending("blink.cmp is not installed at " .. blink_dir)
    return
end
vim.opt.runtimepath:append(blink_dir)

local merge = require("completion.merge")

local PLAIN = vim.lsp.protocol.InsertTextFormat.PlainText
local SNIPPET = vim.lsp.protocol.InsertTextFormat.Snippet
local KIND = vim.lsp.protocol.CompletionItemKind

describe("completion.merge.insert_key", function()
    local word = { label = "foo" }

    it("treats a nil format as PlainText", function()
        assert.are.equal(merge.insert_key(word), merge.insert_key({ label = "foo", insertTextFormat = PLAIN }))
    end)

    it("treats a text-only snippet as its plain text", function()
        local item = { label = "foo", insertText = "foo", insertTextFormat = SNIPPET, kind = KIND.Function }
        assert.are.equal(merge.insert_key(word), merge.insert_key(item))
    end)

    it("prefers textEdit.newText over insertText and label", function()
        local item = { label = "bar", insertText = "baz", textEdit = { newText = "foo" } }
        assert.are.equal(merge.insert_key(word), merge.insert_key(item))
    end)

    it("keeps snippets with placeholders apart", function()
        local item = { label = "foo", insertText = "foo($1)", insertTextFormat = SNIPPET, kind = KIND.Function }
        assert.are_not.equal(merge.insert_key(word), merge.insert_key(item))
    end)

    it("keeps Snippet-kind snippets apart", function()
        local item = { label = "foo", insertText = "foo", insertTextFormat = SNIPPET, kind = KIND.Snippet }
        assert.are_not.equal(merge.insert_key(word), merge.insert_key(item))
    end)
end)

describe("completion.merge.merge", function()
    local dictionary = { label = "elephant", source_id = "dictionary" }
    local buffer = { label = "elephant", source_id = "buffer", insertTextFormat = PLAIN }
    local other = { label = "elegant", source_id = "buffer" }
    local snippet = { label = "elephant", source_id = "snippets", insertText = "elephant($1)", insertTextFormat = SNIPPET }

    it("merges items that insert the same text, in list order", function()
        local items = { dictionary, other, buffer, snippet }
        local before = vim.deepcopy(items)
        local rows = merge.merge(items)

        assert.are.equal(3, #rows)
        assert.are.equal("dictionary", rows[1].source_id)
        assert.are.same({ dictionary, buffer }, rows[1].merged)
        assert.are.equal(dictionary, rows[1].merged[1])
        assert.are.equal(other, rows[2])
        assert.are.equal(snippet, rows[3])
        assert.are.same(before, items)
    end)

    it("keeps items of one source apart, and merges each with another source", function()
        local lsp_a = { label = "Path", source_id = "lsp", labelDetails = { description = "pathlib" } }
        local lsp_b = { label = "Path", source_id = "lsp", labelDetails = { description = "other" } }
        local buffer_path = { label = "Path", source_id = "buffer" }
        local rows = merge.merge({ lsp_a, lsp_b, buffer_path })

        assert.are.equal(2, #rows)
        assert.are.same({ lsp_a, buffer_path }, rows[1].merged)
        assert.are.equal(lsp_b, rows[2])
    end)
end)

describe("completion.merge.join_documentation", function()
    it("returns nil without documentation or detail", function()
        assert.is_nil(merge.join_documentation({}))
        assert.is_nil(merge.join_documentation({ { label = "a", source_name = "Buffer" } }))
    end)

    it("joins source name, detail and documentation per item", function()
        local resolved = {
            { label = "a", source_name = "LSP", detail = "fn a()", documentation = { kind = "markdown", value = "*A*" } },
            { label = "a", source_name = "Buffer" },
            { label = "a", source_name = "Dict", documentation = "a letter" },
        }
        assert.are.same({
            kind = "markdown",
            value = table.concat({
                "**LSP**",
                "",
                "```",
                "fn a()",
                "```",
                "",
                "*A*",
                "",
                "---",
                "",
                "**Dict**",
                "",
                "```text",
                "a letter",
                "```",
            }, "\n"),
        }, merge.join_documentation(resolved))
    end)
end)
