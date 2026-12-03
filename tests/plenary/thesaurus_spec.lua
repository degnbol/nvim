---@diagnostic disable: undefined-global
-- Tests for lua/completion/thesaurus.lua: lookups in sorted thesaurus files.

local thesaurus = require("completion.thesaurus")

describe("completion.thesaurus", function()
    local ranked = vim.fn.tempname()
    vim.fn.writefile({
        "big large huge",
        "bigger larger",
        "dog hound",
        "run sprint dash",
        "zebra equine",
    }, ranked)
    local forms = vim.fn.tempname()
    vim.fn.writefile({ "dogs dog", "ran run" }, forms)

    describe("lookup", function()
        it("gives the other words of the line whose first word is the word", function()
            assert.are.same({ "large", "huge" }, thesaurus.lookup(ranked, "big"))
            assert.are.same({ "hound" }, thesaurus.lookup(ranked, "dog"))
            assert.are.same({ "equine" }, thesaurus.lookup(ranked, "zebra"))
        end)

        it("gives nil for a missing word before, between and after all lines", function()
            assert.is_nil(thesaurus.lookup(ranked, "aardvark"))
            assert.is_nil(thesaurus.lookup(ranked, "cat"))
            assert.is_nil(thesaurus.lookup(ranked, "zzz"))
        end)

        it("gives nil for a prefix of a first word, and for a non-first word", function()
            assert.is_nil(thesaurus.lookup(ranked, "bi"))
            assert.is_nil(thesaurus.lookup(ranked, "large"))
        end)

        it("gives nil for a missing file", function()
            assert.is_nil(thesaurus.lookup(vim.fn.tempname(), "big"))
        end)
    end)

    describe("synonyms", function()
        it("gives the synonyms of the base of a form", function()
            assert.are.same({ "hound" }, thesaurus.synonyms(ranked, forms, "dogs"))
            assert.are.same({ "sprint", "dash" }, thesaurus.synonyms(ranked, forms, "ran"))
        end)

        it("folds the case of the word", function()
            assert.are.same({ "large", "huge" }, thesaurus.synonyms(ranked, forms, "Big"))
        end)

        it("gives nil for a word without a line or a base", function()
            assert.is_nil(thesaurus.synonyms(ranked, forms, "cats"))
        end)
    end)
end)
