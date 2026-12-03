---@diagnostic disable: undefined-global
-- Tests for lua/completion/thesaurus.lua: thesaurus lines and the synonyms of a keyword.

local thesaurus = require("completion.thesaurus")

describe("completion.thesaurus", function()
    local entries = thesaurus.parse({
        "Thesaurus uses encoding ISO8859-1",
        "",
        "big large Huge",
        "small little tiny",
        "great big grand",
    })

    it("parses one lowercased word list per line, without the header and empty lines", function()
        assert.are.same({
            { "big", "large", "huge" },
            { "small", "little", "tiny" },
            { "great", "big", "grand" },
        }, entries)
    end)

    local index = thesaurus.index(entries)

    it("gives all words of a line where a non-first word starts with the keyword", function()
        assert.are.same({ "small", "little", "tiny" }, thesaurus.synonyms(index, "lit"))
    end)

    it("merges the lines that match, in file order, without duplicates", function()
        assert.are.same({ "big", "large", "huge", "great", "grand" }, thesaurus.synonyms(index, "big"))
    end)

    it("folds the case of the keyword", function()
        assert.are.same({ "big", "large", "huge" }, thesaurus.synonyms(index, "HU"))
    end)
end)
