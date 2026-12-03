-- blink.cmp source: synonyms of the word under the cursor, from the 'thesaurus'
-- files ranked by install/thesaurus_rank.py: lines keyed by their first word
-- and sorted by byte order, unlike native 'thesaurus' files. A synonym replaces the word
-- rather than finishing it, so M.request deletes the word and the menu lists
-- its synonyms; typed text then filters the synonyms, and M.cancel gives the
-- word back. A selected synonym shows its WordNet definitions.
local Kind = vim.lsp.protocol.CompletionItemKind
local wordnet = require "completion.wordnet"

--- @class completion.Thesaurus : blink.cmp.Source
local M = {}

--- The deleted word of the current request, where it was, and its synonyms.
--- @type { word: string, row: integer, col: integer, synonyms: string[] }|nil
local request

function M.new()
    return setmetatable({}, { __index = M })
end

--- The other words of the line whose first word is `word`. Reads O(log n)
--- lines, not the whole file.
--- @param path string File of lines `word other1 other2 ...`, sorted by byte order.
--- @param word string
--- @return string[]|nil words Nil without such a line or without the file.
function M.lookup(path, word)
    local file = io.open(path, "rb")
    if not file then return nil end
    -- The line of `word`, if any, starts in [lo, hi); lo is a line start.
    local lo, hi = 0, file:seek("end")
    local words
    while lo < hi do
        local mid = math.floor((lo + hi) / 2)
        -- Go to the first line that starts at mid or after.
        file:seek("set", math.max(mid - 1, 0))
        if mid > 0 then file:read("*l") end
        local line = file:read("*l")
        local head, rest = (line or ""):match("^(%S+)(.*)$")
        if head == word then
            words = vim.split(rest, " ", { trimempty = true })
            break
        -- LuaJIT compares bytes, as the files are sorted.
        elseif head and head < word then
            lo = file:seek()
        else
            hi = mid
        end
    end
    file:close()
    return words
end

--- Synonyms of a word, or of its base if it has no line of its own.
--- @param path string File of lines `word syn1 syn2 ...`, sorted by byte order.
--- @param forms_path string|nil File of lines `form base`, sorted by byte order.
--- @param word string Matched without case.
--- @return string[]|nil synonyms In file order. Nil if neither `word` nor its base has a line.
function M.synonyms(path, forms_path, word)
    word = word:lower()
    local synonyms = M.lookup(path, word)
    if synonyms or not forms_path then return synonyms end
    local base = M.lookup(forms_path, word)
    return base and M.lookup(path, base[1])
end

--- Synonyms of a word from the first 'thesaurus' file that has them. The forms
--- of `x.ranked.txt` are in `x.forms.txt`.
--- @param word string
--- @return string[]|nil synonyms Nil if no file has a line for the word.
local function synonyms_of(word)
    for _, path in ipairs(vim.opt.thesaurus:get()) do
        local stem = path:match("^(.*%.)ranked%.txt$")
        local synonyms = M.synonyms(path, stem and stem .. "forms.txt", word)
        if synonyms then return synonyms end
    end
end

--- Deletes the keyword under the cursor and opens the completion menu with
--- its synonyms. Does nothing without a keyword, and keeps a keyword without synonyms and notifies.
function M.request()
    local row, col = unpack(vim.api.nvim_win_get_cursor(0))
    local line = vim.api.nvim_get_current_line()
    local start, stop = require("blink.cmp.fuzzy").get_keyword_range(line, col, "full")
    local word = line:sub(start + 1, stop)
    if word == "" then return end
    local synonyms = synonyms_of(word)
    if not synonyms then
        vim.notify(("No synonyms of '%s'"):format(word), vim.log.levels.INFO)
        return
    end
    local this = { word = word, row = row, col = start, synonyms = synonyms }
    request = this
    vim.api.nvim_buf_set_text(0, row - 1, start, row - 1, stop, {})
    vim.api.nvim_win_set_cursor(0, { row, start })
    -- A menu open before the request, or of an earlier request, hides after
    -- this returns. Only a context that `show` below creates has a larger id.
    local last_context_id = require("blink.cmp.completion.trigger").current_context_id
    vim.api.nvim_create_autocmd("User", {
        pattern = "BlinkCmpHide",
        callback = function(event)
            local context = event.data.context
            if not (context and context.id > last_context_id) then return end
            if request == this then request = nil end
            return true
        end,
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
    for i, synonym in ipairs(request and request.synonyms or {}) do
        items[i] = { label = synonym, kind = Kind.Text, sortText = ("%05d"):format(i) }
    end
    callback({ is_incomplete_forward = false, is_incomplete_backward = false, items = items })
end

M.resolve = wordnet.resolve

return M
