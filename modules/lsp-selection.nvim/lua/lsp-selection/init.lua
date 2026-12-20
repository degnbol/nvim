local M = {}

--- The `server_capabilities.experimental` key with which a server accepts a
--- Range as the `position` of a request, by method.
M.capabilities = {
    ["textDocument/hover"] = "hoverRange",
    ["textDocument/definition"] = "definitionRange",
}

--- The Visual selection of the current window. A blockwise selection gives
--- the range from its first to its last character.
--- @return vim.Range end-exclusive
local function visual_range()
    local mode = vim.fn.mode()
    assert(vim.list_contains({ "v", "V", "\22" }, mode), "not in Visual mode")
    local bounds = vim.fn.getregionpos(vim.fn.getpos "v", vim.fn.getpos ".", { type = mode, bounds = true })[1]
    -- 1-indexed byte columns. The end column is the last byte of the last
    -- character, or 0 on an empty line.
    local first, last = bounds[1], bounds[2]
    return vim.range(0, first[2] - 1, math.max(0, first[3] - 1), last[2] - 1, last[3])
end

--- Per-client params for `method`, taken from the current window and Visual
--- selection when called. A client whose server sets
--- `experimental[M.capabilities[method]]` to true gets the selection as an
--- `lsp.Range` in `position`. Any other client gets the cursor.
--- @param method string a method of `M.capabilities`
--- @return fun(client: vim.lsp.Client, bufnr: integer): table params for vim.lsp.buf_request_all()
function M.params(method)
    local capability = assert(M.capabilities[method], "no Range extension for " .. method)
    local selection = visual_range()
    local cursor = vim.pos.cursor(0)
    return function(client, bufnr)
        local ranged = vim.tbl_get(client.server_capabilities, "experimental", capability) == true
        return {
            textDocument = vim.lsp.util.make_text_document_params(bufnr),
            position = ranged and selection:to_lsp(client.offset_encoding) or cursor:to_lsp(client.offset_encoding),
        }
    end
end

--- Send textDocument/definition to the clients of the current buffer, with
--- the Visual selection as the position for a server that accepts a Range
--- and the cursor for any other. With `on_list`, pass it the locations
--- of all clients as |vim.lsp.ListOpts| `on_list` gets them. Else put them in
--- the quickfix list, and jump to a single location with a tagstack entry
--- named by the first line of the selected text, or open the list for
--- several. Ends Visual mode.
--- @param on_list fun(what: vim.fn.setqflist.what)|nil
function M.definition(on_list)
    local method = "textDocument/definition"
    local bufnr = vim.api.nvim_get_current_buf()
    if #vim.lsp.get_clients { bufnr = bufnr, method = method } == 0 then
        vim.notify(method .. " is not supported by any client of the buffer", vim.log.levels.WARN)
        return
    end
    local selection = visual_range()
    local tagname = vim.api.nvim_buf_get_text(bufnr, selection[1], selection[2], selection[3], selection[4], {})[1]
    local from = vim.fn.getpos "."
    from[1] = bufnr
    local params = M.params(method)
    -- Else a jump moves the cursor in Visual mode and stretches the selection.
    vim.api.nvim_feedkeys(vim.keycode "<Esc>", "nx", false)

    vim.lsp.buf_request_all(bufnr, method, params, function(results)
        local items = {}
        for client_id, reply in vim.spairs(results) do
            if reply.err then
                vim.notify(("%s (client %d): %s"):format(method, client_id, reply.err.message), vim.log.levels.WARN)
            elseif reply.result then
                local client = assert(vim.lsp.get_client_by_id(client_id))
                local locations = vim.islist(reply.result) and reply.result or { reply.result }
                vim.list_extend(items, vim.lsp.util.locations_to_items(locations, client.offset_encoding))
            end
        end
        if #items == 0 then
            vim.notify("No definition found", vim.log.levels.INFO)
            return
        end

        local what = { title = "Definition", items = items, context = { bufnr = bufnr, method = method } }
        if on_list then return on_list(what) end
        vim.fn.setqflist({}, " ", what)
        if #items == 1 then
            vim.fn.settagstack(vim.fn.bufwinid(bufnr), { items = { { tagname = tagname, from = from } } }, "t")
            vim.cmd.cfirst()
        else
            vim.cmd "botright copen"
        end
    end)
end

return M
