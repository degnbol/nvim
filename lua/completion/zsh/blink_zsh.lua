-- blink.cmp source: the completions zsh's completion system gives for the text
-- before the cursor, captured by capture.zsh.
local capture = vim.fs.joinpath(vim.fs.dirname(debug.getinfo(1, "S").source:sub(2)), "capture.zsh")

--- @class completion.Zsh : blink.cmp.Source
local M = {}

function M.new()
    return setmetatable({}, { __index = M })
end

--- Completion items from completion lines. Items sort shortest label first,
--- then alphabetically.
--- @param lines string[] Lines `label -- description` or `label`, with an optional trailing `\r`.
--- @return blink.cmp.CompletionItem[] items One per label, the first line wins.
function M.parse(lines)
    local items, seen = {}, {}
    for _, line in ipairs(lines) do
        line = line:gsub("\r", "")
        local label, description = line:match("^(.-) %-%- (.*)$")
        label = label or line
        -- _match lists a $ word a second time.
        if label ~= "" and not seen[label] then
            seen[label] = true
            table.insert(items, {
                label = label,
                documentation = description ~= "" and description or nil,
                -- compsys emits items in an arbitrary order and blink scores
                -- every prefix match equally, so the base command (`cargo`,
                -- `run`) would be buried behind longer siblings
                -- (`cargo-install-update`, `run-clang-tidy`).
                sortText = ("%03d%s"):format(#label, label),
            })
        end
    end
    return items
end

--- @param ctx blink.cmp.Context
--- @param callback fun(response: blink.cmp.CompletionResponse)
--- @return fun() cancel Kills the zsh process.
function M:get_completions(ctx, callback)
    local col = ctx.cursor[2]
    local before = ctx.line:sub(1, col)
    local row = ctx.cursor[1] - 1
    local range = {
        start = { line = row, character = before:find("%S*$") - 1 },
        ["end"] = { line = row, character = col },
    }
    local cancelled = false
    local process = vim.system({ "zsh", capture, before }, { text = true }, vim.schedule_wrap(function(result)
        if cancelled then return end
        -- A capture without completions also exits non-zero, but without stderr.
        if result.code ~= 0 and (result.stderr or "") ~= "" then
            vim.notify("zsh completion: " .. result.stderr, vim.log.levels.WARN)
        end
        local items = M.parse(vim.split(result.stdout or "", "\n"))
        for _, item in ipairs(items) do
            item.textEdit = { range = range, newText = item.label }
        end
        callback({ is_incomplete_forward = true, is_incomplete_backward = true, items = items })
    end))
    return function()
        cancelled = true
        if not process:is_closing() then
            process:kill("sigterm")
        end
    end
end

return M
