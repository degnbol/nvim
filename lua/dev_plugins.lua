local M = {}

--- Plugins developed in a checkout outside the config: the checkout's path, and
--- the git URL that vim.pack installs the plugin from where the checkout is
--- missing, e.g. in the copy of the config on a `:connect` remote.
local CHECKOUTS = {
    { path = "~/dotfiles/projects/agentic.nvim", src = "https://github.com/degnbol/agentic.nvim" },
}

--- Append a plugin directory, and its after/ directory if any, to the runtimepath.
--- @param base string
local function append(base)
    vim.opt.runtimepath:append(base)
    local after_dir = base .. "/after"
    if vim.uv.fs_stat(after_dir) then vim.opt.runtimepath:append(after_dir) end
end

--- Add every local plugin under <root>/modules, and every checkout of
--- CHECKOUTS that exists, to the runtimepath.
--- @param root string
--- @return string[] bases Plugin directories, in rtp order.
function M.add(root)
    --- @type string[]
    local bases = {}
    for mod, kind in vim.fs.dir(root .. "/modules") do
        if kind == "directory" then table.insert(bases, root .. "/modules/" .. mod) end
    end
    for _, checkout in ipairs(CHECKOUTS) do
        local path = vim.fs.normalize(checkout.path)
        if vim.uv.fs_stat(path) then table.insert(bases, path) end
    end
    for _, base in ipairs(bases) do append(base) end
    return bases
end

--- The git URLs of the CHECKOUTS that do not exist on this machine.
--- @return string[] srcs
function M.missing_srcs()
    --- @type string[]
    local srcs = {}
    for _, checkout in ipairs(CHECKOUTS) do
        if not vim.uv.fs_stat(vim.fs.normalize(checkout.path)) then table.insert(srcs, checkout.src) end
    end
    return srcs
end

return M
