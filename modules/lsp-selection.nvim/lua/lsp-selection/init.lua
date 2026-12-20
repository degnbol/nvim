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

--- Leave Visual mode and call `fn`. While `fn` runs, a request of a method of
--- `M.capabilities` to a client of the current buffer whose server sets that
--- capability to true goes out with the selection as an `lsp.Range` in
--- `position`. The params that `fn` built, and the reply context, keep the
--- cursor position. Only requests that `fn` sends before it returns get the
--- Range, as |vim.lsp.buf.hover()| and |vim.lsp.buf.definition()| do.
--- @param fn fun() e.g. vim.lsp.buf.hover
function M.with_selection(fn)
    local selection = visual_range()
    -- Before the request: core drops a hover reply when the cursor has moved
    -- since, and leaving Visual mode moves a cursor past the end of the line.
    vim.api.nvim_feedkeys(vim.keycode "<Esc>", "nx", false)

    --- @type table<vim.lsp.rpc.PublicClient, function> the original request function by client rpc
    local originals = {}
    for _, client in ipairs(vim.lsp.get_clients { bufnr = 0 }) do
        local experimental = client.server_capabilities.experimental or {}
        local request = client.rpc.request
        originals[client.rpc] = request
        client.rpc.request = function(method, params, ...)
            if experimental[M.capabilities[method]] == true then
                local position = selection:to_lsp(client.offset_encoding)
                params = vim.tbl_extend("force", params, { position = position })
            end
            return request(method, params, ...)
        end
    end
    local ok, err = pcall(fn)
    for rpc, request in pairs(originals) do
        rpc.request = request
    end
    if not ok then error(err, 0) end
end

return M
