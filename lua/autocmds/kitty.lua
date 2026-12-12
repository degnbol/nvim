-- Publish kitty user variables for kitty maps (`--when-focus-on var:nvim`) and
-- the kitty session saver, and keep the server running when its kitty window
-- closes, so `nvim --remote-ui --server ADDR` can reattach.
local grp = vim.api.nvim_create_augroup("KittySetVar", { clear = true })

local NAMES = { "nvim", "nvim_argv", "agentic_session" }

--- Write a kitty SetUserVar escape sequence to the terminals of the UIs.
--- @param name string Variable name
--- @param value string|nil Value to set, or nil to clear
local function send_user_var(name, value)
    if value then
        local b64 = vim.base64.encode(value)
        vim.api.nvim_ui_send(("\x1b]1337;SetUserVar=%s=%s\007"):format(name, b64))
    else
        vim.api.nvim_ui_send(("\x1b]1337;SetUserVar=%s\007"):format(name))
    end
end

--- Store a kitty user variable in g:kitty_user_vars, which other processes can
--- read with `nvim --remote-expr`, and send it to the UIs.
--- @param name string Variable name
--- @param value string|nil Value to set, or nil to clear
local function set_user_var(name, value)
    local vars = vim.g.kitty_user_vars or {}
    vars[name] = value
    vim.g.kitty_user_vars = vars
    send_user_var(name, value)
end

--- Send all variables in NAMES, the unset ones as clears: a UI that attached
--- after a `:connect` from another server holds that server's values.
local function send_user_vars()
    local vars = vim.g.kitty_user_vars or {}
    for _, name in ipairs(NAMES) do
        send_user_var(name, vars[name])
    end
end

set_user_var("nvim", vim.v.servername)
set_user_var("nvim_argv", vim.json.encode(vim.tbl_filter(function(arg) return arg ~= "--embed" end, vim.v.argv)))

vim.api.nvim_create_autocmd("UIEnter", {
    group = grp,
    callback = function()
        local chan = vim.v.event.chan
        local ui = vim.iter(vim.api.nvim_list_uis()):find(function(ui) return ui.chan == chan end)
        if ui and ui.stdout_tty and vim.env.KITTY_WINDOW_ID then
            vim.api.nvim_chan_set(chan, { detach = true })
        end
        send_user_vars()
    end,
})

vim.api.nvim_create_autocmd("VimResume", { group = grp, callback = send_user_vars })

-- Track agentic.nvim session ID for kitty session restore.
-- Fired by session_manager.lua on new session and session load (/new, /clear).
vim.api.nvim_create_autocmd("User", {
    group = grp,
    pattern = "AgenticSessionChanged",
    callback = function(ev)
        local id = ev.data and ev.data.session_id
        set_user_var("agentic_session", id)
    end,
})

vim.api.nvim_create_autocmd({ "VimLeave", "VimSuspend" }, {
    group = grp,
    callback = function()
        for _, name in ipairs(NAMES) do
            send_user_var(name)
        end
    end,
})
