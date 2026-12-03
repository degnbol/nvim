-- blink.cmp source: synonyms from the 'thesaurus' files, matched as native
-- i_CTRL-X_CTRL-T matches them. A synonym replaces the word rather than
-- finishing it, so M.request deletes the word and the menu lists its synonyms;
-- typed text then filters the synonyms, and M.cancel gives the word back.
local Kind = vim.lsp.protocol.CompletionItemKind

--- @class completion.Thesaurus : blink.cmp.Source
local M = {}

--- @class completion.ThesaurusIndex
--- @field entries string[][] Lowercased word lists, one per thesaurus line.
--- @field words string[] Unique words, sorted.
--- @field entry_ids table<string, integer[]> Indices of the entries that have each word.

--- Index of the 'thesaurus' files, built on first use.
--- @type completion.ThesaurusIndex|nil
local index

--- The deleted word of the current request and where it was.
--- @type { word: string, row: integer, col: integer }|nil
local request

function M.new()
    return setmetatable({}, { __index = M })
end

--- Word lists of thesaurus lines.
--- @param lines string[] Lines of whitespace-separated words. A first line
---   `Thesaurus uses encoding ...` is a header.
--- @return string[][] entries One lowercased word list per non-empty line.
function M.parse(lines)
    local entries = {}
    for i, line in ipairs(lines) do
        if not (i == 1 and vim.startswith(line, "Thesaurus uses encoding")) then
            local words = vim.split(line:lower(), "%s+", { trimempty = true })
            if #words > 0 then table.insert(entries, words) end
        end
    end
    return entries
end

--- Sorted words and the entries of each word, for prefix search. A linear scan
--- of the 75k-line English thesaurus takes about 70 ms per search.
--- @param entries string[][] Lowercased word lists.
--- @return completion.ThesaurusIndex
function M.index(entries)
    local entry_ids = {}
    for i, entry in ipairs(entries) do
        for _, word in ipairs(entry) do
            local ids = entry_ids[word]
            if not ids then
                ids = {}
                entry_ids[word] = ids
            end
            ids[#ids + 1] = i
        end
    end
    local words = vim.tbl_keys(entry_ids)
    table.sort(words)
    return { entries = entries, words = words, entry_ids = entry_ids }
end

--- Position of the first word that is not less than `keyword`.
--- @param words string[] Sorted.
--- @param keyword string
--- @return integer i 1-based; #words + 1 if all words are less.
local function lower_bound(words, keyword)
    local lo, hi = 1, #words + 1
    while lo < hi do
        local mid = math.floor((lo + hi) / 2)
        if words[mid] < keyword then lo = mid + 1 else hi = mid end
    end
    return lo
end

--- All words of the entries that have a word starting with the keyword, as
--- native i_CTRL-X_CTRL-T gives them.
--- @param thesaurus completion.ThesaurusIndex
--- @param keyword string Prefix; matched without case.
--- @return string[] words Unique, in entry order.
function M.synonyms(thesaurus, keyword)
    keyword = keyword:lower()
    local matched = {}
    for i = lower_bound(thesaurus.words, keyword), #thesaurus.words do
        local word = thesaurus.words[i]
        if word:sub(1, #keyword) ~= keyword then break end
        for _, id in ipairs(thesaurus.entry_ids[word]) do matched[id] = true end
    end
    local ids = vim.tbl_keys(matched)
    table.sort(ids)

    local words, seen = {}, {}
    for _, id in ipairs(ids) do
        for _, word in ipairs(thesaurus.entries[id]) do
            if not seen[word] then
                seen[word] = true
                words[#words + 1] = word
            end
        end
    end
    return words
end

--- Index of the 'thesaurus' files that exist.
--- @return completion.ThesaurusIndex
local function read_index()
    local entries = {}
    for _, path in ipairs(vim.opt.thesaurus:get()) do
        if vim.uv.fs_stat(path) then
            vim.list_extend(entries, M.parse(vim.fn.readfile(path)))
        end
    end
    return M.index(entries)
end

--- Synonyms of a word, without the word itself.
--- @param word string
--- @return string[] synonyms
local function synonyms_of(word)
    index = index or read_index()
    word = word:lower()
    return vim.tbl_filter(function(synonym) return synonym ~= word end, M.synonyms(index, word))
end

--- Deletes the keyword before the cursor and opens the completion menu with
--- its synonyms. Does nothing without a keyword, and keeps a keyword without synonyms.
function M.request()
    local row, col = unpack(vim.api.nvim_win_get_cursor(0))
    local line = vim.api.nvim_get_current_line()
    local start = require("blink.cmp.fuzzy").get_keyword_range(line, col, "prefix")
    local word = line:sub(start + 1, col)
    if word == "" then return end
    if #synonyms_of(word) == 0 then
        vim.notify(("No synonyms of '%s'"):format(word), vim.log.levels.INFO)
        return
    end
    request = { word = word, row = row, col = start }
    vim.api.nvim_buf_set_text(0, row - 1, start, row - 1, col, {})
    vim.api.nvim_win_set_cursor(0, { row, start })
    vim.api.nvim_create_autocmd("User", {
        pattern = "BlinkCmpHide",
        once = true,
        callback = function() request = nil end,
    })
    require("blink.cmp").show({ providers = { "thesaurus" } })
end

--- Closes the menu of a request and puts the deleted word back in place of
--- the text typed since.
--- @param cmp table The blink.cmp module.
--- @return boolean|nil handled Nil when no request is open.
function M.cancel(cmp)
    if not request then return end
    local deleted = request
    return cmp.cancel({
        callback = function()
            local row, col = unpack(vim.api.nvim_win_get_cursor(0))
            if row ~= deleted.row or col < deleted.col then return end
            vim.api.nvim_buf_set_text(0, row - 1, deleted.col, row - 1, col, { deleted.word })
            vim.api.nvim_win_set_cursor(0, { row, deleted.col + #deleted.word })
        end,
    })
end

--- @param _ blink.cmp.Context
--- @param callback fun(response: blink.cmp.CompletionResponse)
function M:get_completions(_, callback)
    local items = {}
    for i, synonym in ipairs(request and synonyms_of(request.word) or {}) do
        items[i] = { label = synonym, kind = Kind.Text, sortText = ("%05d"):format(i) }
    end
    callback({ is_incomplete_forward = false, is_incomplete_backward = false, items = items })
end

return M
