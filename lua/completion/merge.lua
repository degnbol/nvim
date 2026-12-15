-- Merge of blink.cmp completion items that insert the same text, across sources.
-- blink has no hook that sees the items of all sources
-- (https://github.com/saghen/blink.cmp/issues/1222).

local async = require "blink.cmp.lib.async"
local snippet_utils = require "blink.cmp.sources.snippets.utils"

local PLAIN = vim.lsp.protocol.InsertTextFormat.PlainText
local SNIPPET = vim.lsp.protocol.InsertTextFormat.Snippet
local KIND_SNIPPET = vim.lsp.protocol.CompletionItemKind.Snippet

--- @class blink.cmp.CompletionItem
--- @field merged? blink.cmp.CompletionItem[] items that insert the same text, in list order

local M = {}

--- Key that is equal for items that insert the same text in the same format.
--- An item with `insertTextFormat` Snippet and a kind other than Snippet,
--- whose snippet is one text node without a newline, counts as plain text, as
--- blink accepts it as plain text (blink.cmp.completion.accept).
--- @param item blink.cmp.CompletionItem
--- @return string key
function M.insert_key(item)
    local text = item.textEdit and item.textEdit.newText or item.insertText or item.label
    local format = item.insertTextFormat or PLAIN
    if format == SNIPPET and item.kind ~= KIND_SNIPPET then
        local parsed = snippet_utils.safe_parse(text)
        if parsed ~= nil
            and #parsed.data.children == 1
            and parsed.data.children[1].type == vim.lsp._snippet_grammar.NodeType.Text
            and not tostring(parsed):find("\n", 1, true)
        then
            format = PLAIN
            text = tostring(parsed)
        end
    end
    return format .. "\0" .. text
end

--- Merges items of different sources with equal `insert_key` into one merged
--- item at the position of the first of them: a shallow copy of the first,
--- with `merged`. Items of one source stay apart, as they can differ in what
--- the text does not show, e.g. the module of an auto-import. An item without
--- equals is returned as is. The input items are not changed.
--- @param items blink.cmp.CompletionItem[]
--- @return blink.cmp.CompletionItem[] merged_items
function M.merge(items)
    local merged_items = {}
    --- @type table<string, { i: integer, members: blink.cmp.CompletionItem[], source_ids: table<string, true> }[]>
    local groups_by_key = {}
    for _, item in ipairs(items) do
        local key = M.insert_key(item)
        groups_by_key[key] = groups_by_key[key] or {}
        local groups = groups_by_key[key]
        local group = vim.iter(groups):find(function(g)
            return not g.source_ids[item.source_id]
        end)
        if group == nil then
            merged_items[#merged_items + 1] = item
            groups[#groups + 1] = { i = #merged_items, members = { item }, source_ids = { [item.source_id] = true } }
        else
            group.members[#group.members + 1] = item
            group.source_ids[item.source_id] = true
            local merged_item = vim.tbl_extend("force", {}, group.members[1])
            merged_item.merged = group.members
            merged_items[group.i] = merged_item
        end
    end
    return merged_items
end

--- Fenced code block of `text`.
--- @param text string
--- @param lang string info string of the block, "" for none
--- @return string
local function fence(text, lang)
    return ("```%s\n%s\n```"):format(lang, text)
end

--- Markdown of the source name, detail and documentation of each item with
--- detail or documentation, separated by horizontal rules. Detail goes in a
--- code block, plaintext documentation in a `text` code block.
--- @param items blink.cmp.CompletionItem[]
--- @return lsp.MarkupContent|nil documentation
function M.join_documentation(items)
    local sections = {}
    for _, item in ipairs(items) do
        local parts = { ("**%s**"):format(item.source_name) }
        if item.detail and item.detail ~= "" then
            parts[#parts + 1] = fence(item.detail, "")
        end
        local doc = item.documentation
        if type(doc) == "string" then
            parts[#parts + 1] = fence(doc, "text")
        elseif type(doc) == "table" then
            parts[#parts + 1] = doc.kind == "markdown" and doc.value or fence(doc.value, "text")
        end
        if #parts > 1 then
            sections[#sections + 1] = table.concat(parts, "\n\n")
        end
    end
    if #sections == 0 then return nil end
    return { kind = "markdown", value = table.concat(sections, "\n\n---\n\n") }
end

--- The first item with additional text edits or a command, else the first item.
--- @param items blink.cmp.CompletionItem[]
--- @return blink.cmp.CompletionItem
local function first_with_edits_or_command(items)
    for _, item in ipairs(items) do
        if (item.additionalTextEdits and #item.additionalTextEdits > 0) or item.command then
            return item
        end
    end
    return items[1]
end

local installed = false

--- Wraps blink's `list.fuzzy` to merge items with `M.merge`, and
--- `sources.resolve` to resolve every member of a merged item. The resolved
--- item has the additional edits and command of one member, and the
--- documentation and detail of all members in `documentation`. A member that
--- fails or times out stays unresolved. Calls after the first do nothing.
function M.setup()
    if installed then return end
    installed = true

    local list = require "blink.cmp.completion.list"
    local fuzzy = list.fuzzy
    list.fuzzy = function(context, items_by_source)
        return M.merge(fuzzy(context, items_by_source))
    end

    local sources = require "blink.cmp.sources.lib"
    local resolve = sources.resolve
    sources.resolve = function(context, item)
        if item.merged == nil then return resolve(context, item) end

        -- below accept's resolve timeout, so that accept gets the merged item
        local timeout_ms = math.floor(require("blink.cmp.config").completion.accept.resolve_timeout_ms * 0.8)
        local tasks = vim.tbl_map(function(member)
            return resolve(context, member)
                :timeout(timeout_ms)
                :catch(function() return member end)
                :map(function(resolved)
                    return resolved or member
                end)
        end, item.merged)

        return async.task.all(tasks):map(function(resolved)
            -- many LSPs send auto-import edits only on resolve
            local merged_item = vim.tbl_extend("force", {}, first_with_edits_or_command(resolved))
            merged_item.documentation = M.join_documentation(resolved)
            merged_item.detail = nil
            return merged_item
        end)
    end
end

return M
