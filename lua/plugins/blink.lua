local map = require "utils/keymap"
local ngram = require "completion.ngram"
local prose = require "completion.prose"
-- Using blink since it seems to be more responsive,
-- and allows typo, frecency, etc.

-- TODO:
-- Consider other sources. Mentioned on blink's website:
-- https://github.com/netmute/ctags-lsp.nvim
-- https://github.com/kristijanhusak/vim-dadbod-completion

-- TODO:
-- Show nth item.
-- Select nth item with e.g. 3<C-space>.
-- https://cmp.saghen.dev/recipes#select-nth-item-from-the-list

local source_icon = {
    buffer         = " ",
    omni           = " ",
    lsp            = " ",
    snippets       = " ",
    nvim_lua       = " ",
    nerdfonts      = "󰊪 ",
    latex_symbols  = " ",
    calc           = " ",
    path           = "/ ",
    dictionary     = " ",
    thesaurus      = " ",
    spell          = " ",
    zsh            = "󰞷 ",
    pymol_settings = " ",
    mlr            = "󰓫 ",
    pymol_select   = " ",
    plotly         = " ",
    kitty          = "󰄛 ",
    asciidoc       = " ",
    emoji          = "😃",
}

-- No "lsp": bashls (a bash server) completes generic PATH executables, fully
-- duplicating the zsh source's context-aware command/flag completion -- but with no
-- sortText, so its items tie on score and win the unstable sort, burying the
-- obvious short command (`run` behind `run-clang-tidy`). The zsh source owns command
-- completion; bashls stays attached for hover/diagnostics/symbols, and the
-- buffer source still covers in-file identifiers.
local zsh_sources = { "mlr_columns", "zsh", "path", "snippets", "buffer" }

source_icon.dictionary_full = source_icon.dictionary
source_icon.lsp_snippets = source_icon.snippets

--- A source list function: `sources`, plus the dictionary when the cursor is in prose.
--- The function parses the cursor row of the current buffer's tree-sitter tree.
--- @param sources string[] Provider ids.
--- @return fun(): string[]
local function with_prose(sources)
    local with_dictionary = vim.list_extend(vim.deepcopy(sources), { "dictionary" })
    return function()
        local row, col = unpack(vim.api.nvim_win_get_cursor(0))
        -- The highlighter parses on redraw, so the tree misses what was just typed.
        local highlighter = vim.treesitter.highlighter.active[vim.api.nvim_get_current_buf()]
        if highlighter then highlighter.tree:parse({ row - 1, row }) end
        return prose.is_prose(0, row - 1, col) and with_dictionary or sources
    end
end

--- A provider min_keyword_length: 0 when the menu was opened manually (a chord,
--- <C-space>, <C-n>), else `n`.
--- @param n integer Minimum keyword length for automatic triggers.
--- @return fun(ctx: blink.cmp.Context): integer
local function min_keyword_length(n)
    return function(ctx)
        return ctx.trigger.initial_kind == "manual" and 0 or n
    end
end

--- A keymap rhs that opens the completion menu with only some providers.
--- @param providers string[]|fun(): string[] Provider ids, or a function that gives them.
--- @return fun()
local function show(providers)
    return function()
        require("blink.cmp").show({
            providers = type(providers) == "function" and providers() or providers,
        })
    end
end

--- Whether an 'omnifunc' value is the LSP omnifunc: the Lua function core sets,
--- or the `v:lua` string some LSP configs still set.
--- @param omnifunc string|function
--- @return boolean
local function is_lsp_omnifunc(omnifunc)
    return omnifunc == vim.lsp.omnifunc or omnifunc == "v:lua.vim.lsp.omnifunc"
end

--- Insert-mode CTRL-X chords that open the completion menu, in place of native
--- ins-completion (`:h ins-completion`).
--- @type { [1]: string, [2]: fun(), [3]: string }[] lhs, rhs, description
local request_modes = {
    { "<C-x><C-k>", show { "dictionary_full" }, "Dictionary words" },
    { "<C-x><C-t>", function() require("completion.thesaurus").request() end, "Thesaurus synonyms" },
    { "<C-x><C-s>", show { "spell" }, "Spelling suggestions" },
    { "<C-x>s", show { "spell" }, "Spelling suggestions" },
    { "<C-x><C-f>", show { "path" }, "File names" },
    { "<C-x><C-o>", show(function()
        return { is_lsp_omnifunc(vim.bo.omnifunc) and "lsp" or "omni" }
    end), "Omni completion" },
    { "<C-x><C-n>", show { "buffer" }, "Buffer words" },
    { "<C-x><C-p>", show { "buffer" }, "Buffer words" },
    { "<C-x><C-/>", show { "snippets", "lsp_snippets" }, "Snippets" },
}

local keymap = {
    preset = 'none',
    ['<C-p>'] = { 'select_prev', 'fallback' },
    ['<C-n>'] = { 'show', 'select_next', 'fallback' },
    ['<C-e>'] = { 'hide' },
    ['<C-y>'] = { 'select_and_accept' },
    ['<C-space>'] = { 'show', 'select_and_accept', 'fallback' },
    -- cancel = revert auto_insert and hide completion menu (but stay in insert mode);
    -- after <C-x><C-t>, also put the word back.
    ['<C-c>'] = { function(cmp) return require("completion.thesaurus").cancel(cmp) end, 'cancel', 'fallback' },
    ['<C-b>'] = { 'show_documentation', 'scroll_documentation_up', 'fallback' },
    ['<C-f>'] = { 'show_documentation', 'scroll_documentation_down', 'fallback' },
    -- no fallbacks, since that is just inserting . and ,
    ['<C-,>'] = { 'snippet_backward', 'fallback' },
    ['<C-.>'] = { 'snippet_forward', 'fallback' },
    -- Using builtin.
    -- ['<C-s>'] = { 'show_signature' },
}
-- Same keymaps as opts.keymap. Consistency. <C-space> does the same etc.
local keymap_cmdline = vim.tbl_extend('force', keymap, {
    -- Removing fallback seems to fix mappings doing nothing.
    ['<C-p>'] = { 'select_prev', },
    ['<C-n>'] = { 'show', 'select_next', },
})


return {
    {
        "lazydev.nvim",
        ft = "lua",
        after = function()
            require("lazydev").setup {
                library = {
                    { path = "nvim-treesitter-context", words = { "TSContext" } },
                    { path = "blink.cmp", words = { "blink.cmp" } },
                },
            }
        end,
    },
    {
        'blink.cmp',
        enabled = true,
        event = "InsertEnter",
        before = function()
            -- Also jump between snippets with same mappings in normal mode.
            map.n('<C-,>', function() require "blink.cmp".snippet_backward() end, "snippet_backward")
            map.n('<C-.>', function() require "blink.cmp".snippet_forward() end, "snippet_forward")

            -- Cycle the active choice node, like pressing ? for choices.
            map({ "i", "s", "n" }, "<C-/>", function()
                local luasnip = require "luasnip"
                if luasnip.choice_active() then luasnip.change_choice(1) end
            end, { desc = "Next snippet choice" })
            map({ "i", "s", "n" }, "<C-S-/>", function()
                local luasnip = require "luasnip"
                if luasnip.choice_active() then luasnip.change_choice(-1) end
            end, { desc = "Previous snippet choice" })

            for _, mode in ipairs(request_modes) do
                map.i(unpack(mode))
            end
        end,

        after = function()
            -- Deps with lazy=true but no trigger: load inline
            vim.cmd.packadd("blink-nerdfont.nvim")
            -- blink requires every provider module, e.g. in :checkhealth, while setup() stays on ft=lua.
            vim.cmd.packadd("lazydev.nvim")

            ---@module 'blink.cmp'
            ---@type blink.cmp.Config
            local opts = {
                enabled = function()
                    -- Auto completes aggresively in DAP REPL when no asked.
                    -- I tried setting all the auto-ish settings to false and it still does it.
                    return vim.bo.buftype ~= 'prompt'
                end,
                keymap = keymap,
                cmdline = { keymap = keymap_cmdline, },

                -- Default list of enabled providers defined so that you can extend it
                -- elsewhere in your config, without redefining it, due to `opts_extend`
                sources = {
                    default = with_prose { "lsp", "omni", "path", "snippets", "buffer" },
                    per_filetype = {
                        lua = with_prose { "snippets", "lazydev", "nvim_lua", "lsp", "path", "buffer", "nerdfonts", },
                        sh = with_prose(zsh_sources),
                        zsh = with_prose(zsh_sources),
                        ["sh.zsh"] = with_prose(zsh_sources),
                        python = with_prose { "pymol_settings", "pymol_select", "lsp", "omni", "path", "snippets", "buffer" },
                        julia = with_prose { "plotly", "lsp", "omni", "path", "snippets", "buffer" },
                        kitty = with_prose { "kitty", "snippets", "buffer" },
                        sioyek = with_prose { "sioyek", "snippets", "buffer" },
                        -- lacks LSP, hence the custom asciidoc provider
                        asciidoc = with_prose { "asciidoc", "lsp", "omni", "snippets", "buffer" },
                        tex = with_prose { "lsp", "omni", "path", "snippets", "buffer" },
                    },
                    -- don't lower snippet scores since we use so many custom ones
                    transform_items = function(_, items) return items end,
                    providers = {
                        lsp = {
                            -- Buffer is fallback of LSP by default.
                            -- Change this so we don't have to wait for zero LSP results before getting buffer.
                            fallbacks = {},
                        },
                        -- blink's default compares with the `v:lua` string only.
                        omni = { enabled = function() return not is_lsp_omnifunc(vim.bo.omnifunc) end },
                        -- The snippets of the LSP servers, for <C-x><C-/>.
                        lsp_snippets = {
                            name = "LSP",
                            module = "blink.cmp.sources.lsp",
                            fallbacks = {},
                            transform_items = function(_, items)
                                local Snippet = require('blink.cmp.types').CompletionItemKind.Snippet
                                return vim.tbl_filter(function(item) return item.kind == Snippet end, items)
                            end,
                        },
                        path = {
                            -- When a path is relevant to complete, it usually should.
                            -- Not the root directory alone: a lone `/` also starts
                            -- operators, comments, regexes and commands.
                            score_offset = function(ctx)
                                local cp = require "completion.path"
                                return cp.expanded_dirname(cp.opts, ctx) == "/" and -2 or 10
                            end,
                            opts = require("completion.path").opts,
                        },
                        snippets = {
                            -- from default -3. Make sure path is stil higher.
                            score_offset = -1,
                        },
                        lazydev = {
                            name = "LazyDev",
                            module = "lazydev.integrations.blink",
                            -- make lazydev completions top priority (see `:h blink.cmp`)
                            score_offset = 100,
                        },
                        nvim_lua = {
                            name = "nvim_lua",
                            module = "completion.nvim_lua",
                        },
                        zsh = {
                            name = "zsh",
                            module = "completion.zsh.blink_zsh",
                            -- path owns every word it can list.
                            should_show_items = function(ctx)
                                local cp = require "completion.path"
                                return cp.expanded_dirname(cp.opts, ctx) == nil
                            end,
                        },
                        nerdfonts = {
                            name = "nerdfonts",
                            module = "blink-nerdfont",
                        },
                        pymol_settings = {
                            name = "pymol_settings",
                            module = "completion.pymol.blink_pymol_settings",
                            enabled = function() return vim.g.loaded_pymol end
                        },
                        pymol_select = {
                            name = "pymol_select",
                            module = "completion.pymol.blink_pymol_select",
                            enabled = function() return vim.g.loaded_pymol end
                        },
                        mlr_columns = {
                            name = "mlr",
                            module = "completion.mlr.blink_mlr",
                        },
                        plotly = {
                            name = "plotly",
                            module = "completion.plotlyjs.blink_plotlyjs",
                            enabled = function() return vim.g.loaded_plotly end
                        },
                        kitty = {
                            name = "kitty",
                            module = "kitty-conf",
                        },
                        sioyek = {
                            name = "sioyek",
                            module = "completion.sioyek.blink_sioyek",
                        },
                        asciidoc = {
                            name = "asciidoc",
                            module = "completion.asciidoc.blink_asciidoc",
                        },
                        spell = {
                            name = "spell",
                            module = "completion.spell",
                            min_keyword_length = min_keyword_length(2),
                        },
                        thesaurus = {
                            name = "thesaurus",
                            module = "completion.thesaurus",
                        },
                        -- Prose words, added to the source list when the cursor is in prose.
                        dictionary = {
                            name = "Dict",
                            module = "completion.dictionary",
                            score_offset = -100,
                            max_items = 10,
                            min_keyword_length = min_keyword_length(3),
                            opts = {
                                files = {
                                    vim.fn.stdpath("config") .. "/spell/en.dic",
                                    vim.fn.stdpath("config") .. "/spell/custom.utf8.add",
                                },
                            },
                        },
                        -- Also the WordNet lemmas, for <C-x><C-k>.
                        dictionary_full = {
                            name = "Dict",
                            module = "completion.dictionary",
                            min_keyword_length = min_keyword_length(3),
                            opts = {
                                files = {
                                    vim.fn.stdpath("config") .. "/spell/en.dic",
                                    vim.fn.stdpath("config") .. "/spell/custom.utf8.add",
                                    vim.fn.stdpath("config") .. "/spell/wordnet.txt",
                                },
                            },
                        },
                        buffer = {
                            score_offset = -10,
                            opts = { get_bufnrs = ngram.get_bufnrs },
                            -- boost the words that follow the context words,
                            -- then keep the case of the first character of the keyword
                            transform_items = function(a, items)
                                items = ngram.transform_items(a, items)
                                local keyword = a.get_keyword()
                                local correct, case
                                if keyword:match('^%l') then
                                    correct = '^%u%l+$'
                                    case = string.lower
                                elseif keyword:match('^%u') then
                                    correct = '^%l+$'
                                    case = string.upper
                                else
                                    return items
                                end
                                for _, item in ipairs(items) do
                                    local raw = item.insertText
                                    if raw:match(correct) then
                                        local text = case(raw:sub(1, 1)) .. raw:sub(2)
                                        item.insertText = text
                                        item.label = text
                                    end
                                end
                                -- avoid duplicates from the corrections
                                return vim.list.unique(items, function(item) return item.insertText end)
                            end
                        },
                        -- emoji = {
                        --     module = "blink-emoji",
                        --     name = "Emoji",
                        --     score_offset = 15, -- Tune by preference
                        --     opts = { insert = true }, -- Insert emoji (default) or complete its name
                        -- },
                    },
                },
                completion = {
                    list = {
                        selection = {
                            preselect = false,
                            auto_insert = function(ctx)
                                if ctx.mode == 'cmdline' or vim.bo.buftype == "prompt" then return false end
                                -- nvim 0.13 multicursor: each preview after the first is added at the other
                                -- cursors instead of replacing the last (Lua/API edits mirror as residual text).
                                local mc_ns = vim.api.nvim_create_namespace('nvim.multicursor')
                                return #vim.api.nvim_buf_get_extmarks(0, mc_ns, 0, -1, { limit = 1 }) == 0
                            end,
                        },
                    },
                    documentation = {
                        auto_show = true,
                        auto_show_delay_ms = 0,
                        window = {
                            -- Don't disqualify side directions when little vertical room — we'd rather
                            -- have a short side preview than fall through to placing above the menu.
                            desired_min_height = 1,
                            max_height = 18,
                            -- Fall through to 's' (below menu) before 'n' (above), so the menu stays unobscured.
                            direction_priority = {
                                menu_north = { 'e', 'w', 's', 'n' },
                                menu_south = { 'e', 'w', 's', 'n' },
                            },
                        },
                    },
                    accept = {
                        auto_brackets = {
                            override_brackets_for_filetypes = {
                                tex = { "{", "}" },
                            },
                            -- Synchronously use the kind of the item to determine if brackets should be added
                            kind_resolution = {
                                enabled = true,
                                blocked_filetypes = {
                                    'tex', -- incorrectly inserting brackets after e.g. label completion \cref{fig:...|}
                                },
                            },
                            -- Asynchronously use semantic token to determine if brackets should be added
                            semantic_token_resolution = {
                                enabled = true,
                                -- blocked_filetypes = { },
                                -- How long to wait for semantic tokens to return before assuming no brackets should be added
                                timeout_ms = 400,
                            },
                        },
                    },
                    menu = {
                        -- don't autoshow completion in cmdline
                        auto_show = function(ctx)
                            return ctx.mode ~= 'cmdline' and vim.bo.buftype ~= "prompt"
                        end,
                        draw = {
                            components = {
                                source_icon = {
                                    ellipsis = false,
                                    -- icons of all sources of a merged row (completion.merge)
                                    text = function(ctx)
                                        local icons = {}
                                        for _, member in ipairs(ctx.item.merged or { ctx.item }) do
                                            local icon = source_icon[member.source_id] or " "
                                            if not vim.list_contains(icons, icon) then icons[#icons + 1] = icon end
                                        end
                                        return table.concat(icons)
                                    end,
                                    highlight = 'BlinkCmpSource',
                                },
                            },
                            -- icon at end instead of before word
                            columns = {
                                { "label", gap = 1, "label_description" },
                                {
                                    "kind_icon",
                                    gap = 1,
                                    "source_icon",
                                    -- "source_name"
                                }
                            },
                            -- padding = {0,1},
                            padding = 0,
                            -- Use treesitter to highlight the label text for the given list of sources
                            -- Broken in sh for some reason
                            -- treesitter = { 'lsp' },
                        }
                    },
                    -- Ghost text clashes with auto_insert
                    -- ghost_text = { enabled = true },
                    trigger = {
                        -- Block ':' as a trigger character in typst so it doesn't reset
                        -- the completion context when typing @fig:label references.
                        show_on_blocked_trigger_characters = function()
                            if vim.bo.filetype == 'typst' then
                                return { ' ', '\n', '\t', ':' }
                            end
                            return { ' ', '\n', '\t' }
                        end,
                    },
                    keyword = {
                        -- 'prefix' will fuzzy match on the text before the cursor
                        -- 'full' will fuzzy match on the text before *and* after the cursor
                        -- example: 'foo_|_bar' will match 'foo_' for 'prefix' and 'foo__bar' for 'full'
                        -- range = 'prefix',
                        -- Regex used to get the text when fuzzy matching
                        -- regex = '[-_]\\|\\k',
                        -- After matching with regex, any characters matching this regex at the prefix will be excluded
                        -- exclude_from_prefix_regex = '[\\-]',
                    },
                },
                -- Experimental signature help support.
                -- https://cmp.saghen.dev/configuration/reference.html#signature
                signature = {
                    -- Work on the builtin signature_help.
                    enabled = false,
                    trigger = {
                        -- Don't auto-open signature help. It's too distracting in e.g. julia.
                        -- Actually have to be enabled to have the float update.
                        enabled = true,
                        -- Show the signature help window when the cursor comes after a trigger character when entering insert mode.
                        -- The line above describes the intended purpose, but actually we need this on to update the float.
                        show_on_insert_on_trigger_character = true,
                    },
                },
                appearance = {
                    -- Defaults commented out.
                    -- https://cmp.saghen.dev/configuration/reference.html#completion-menu
                    kind_icons = {
                        -- Text = '󰉿',
                        -- Method = '󰊕',
                        -- Function = '󰊕',
                        -- Constructor = '󰒓',
                        --
                        -- Field = '󰜢',
                        -- Variable = '󰆦',
                        -- Property = '󰖷',
                        --
                        -- Class = '󱡠',
                        -- Interface = '󱡠',
                        -- Struct = '󱡠',
                        -- Module = '󰅩',
                        --
                        -- Unit = '󰪚',
                        -- Value = '󰦨',
                        -- Enum = '󰦨',
                        -- EnumMember = '󰦨',
                        --
                        -- Keyword = '󰻾',
                        -- Constant = '󰏿',
                        --
                        -- Snippet = '󱄽',
                        -- Color = '󰏘',
                        -- File = '󰈔',
                        -- Reference = '󰬲',
                        -- Folder = '󰉋',
                        -- Event = '󱐋',
                        Operator = '±',
                        -- TypeParameter = '󰬛',
                    },
                },
                snippets = {
                    preset = "luasnip",
                },
            }

            require('blink.cmp').setup(opts)
            require('completion.merge').setup()

            -- agentic.nvim sends its slash commands some time after the input
            -- buffer opens. Query the sources again so the open menu (or the
            -- empty list of e.g. `/sk`) gets them, unless an item is selected.
            -- `providers` makes a new context id, which the LSP cache keys on.
            vim.api.nvim_create_autocmd("User", {
                pattern = "AgenticSlashCommandsChanged",
                callback = function(ev)
                    local trigger = require('blink.cmp.completion.trigger')
                    if ev.data.buf ~= vim.api.nvim_get_current_buf()
                        or trigger.context == nil
                        or require('blink.cmp.completion.list').is_explicitly_selected
                    then
                        return
                    end
                    trigger.show({
                        force = true,
                        providers = trigger.context.providers,
                        trigger_kind = 'keyword',
                    })
                end,
            })

            -- Override two hardcoded defaults blink doesn't expose as config:
            -- 1. zindex: docs and menu both default to 1001 (blink.cmp.lib.window),
            --    and ties resolve to draw order — docs open after the menu so they
            --    cover it on collision. 1000 keeps the menu visually on top.
            -- 2. conceallevel: blink hardcodes 2; bump to 3 so escape backslashes
            --    (\_, \* — concealed via after/queries/markdown_inline) fully hide,
            --    matching the LSP hover float. Entities are already decoded to
            --    glyphs upstream (plugin/keymaps.lua), so level 3 hides nothing else.
            local docs_win = require('blink.cmp.completion.windows.documentation').win
            local orig_open = docs_win.open
            function docs_win:open()
                orig_open(self)
                if self.id then
                    pcall(vim.api.nvim_win_set_config, self.id, { zindex = 1000 })
                    vim.wo[self.id].conceallevel = 3
                end
            end

            -- Patch path source: resolve the directory with $(git root) and
            -- $NAME expanded (completion.path). Also show hidden files when
            -- cursor is right after a
            -- '.' with no keyword chars after (e.g. "~/nvim/.|"). Upstream's
            -- include_hidden check only fires when length > 0 OR the dot is at
            -- start_col (cursor before a dot), missing the explicit-dot case.
            local path_module = require('blink.cmp.sources.path')
            local path_lib = require('blink.cmp.sources.path.lib')
            function path_module:get_completions(context, callback)
                callback = vim.schedule_wrap(callback)
                local dirname = require("completion.path").expanded_dirname(self.opts, context)
                if not dirname then
                    return callback({
                        is_incomplete_forward = false,
                        is_incomplete_backward = false,
                        items = {},
                    })
                end
                local sc = context.bounds.start_col
                local include_hidden = self.opts.show_hidden_files_by_default
                    or context.line:sub(sc, sc) == '.'
                    or context.line:sub(sc - 1, sc - 1) == '.'
                path_lib.candidates(context, dirname, include_hidden, self.opts)
                    :map(function(items)
                        callback({
                            is_incomplete_forward = false,
                            is_incomplete_backward = false,
                            items = items,
                        })
                    end)
                    :catch(function() callback() end)
            end

            -- In typst, treat ':' as part of keywords so completion stays open
            -- for @fig:label, @sec:name references. Blink's keyword chars are
            -- hardcoded (letters, digits, underscore, hyphen) in both the Rust
            -- and Lua implementations. This extends them for typst buffers.
            local fuzzy = require('blink.cmp.fuzzy')

            local orig_is_kw = fuzzy.is_keyword_character
            function fuzzy.is_keyword_character(char)
                if char == ':' and vim.bo.filetype == 'typst' then return true end
                return orig_is_kw(char)
            end

            local orig_range = fuzzy.get_keyword_range
            function fuzzy.get_keyword_range(line, col, range)
                local s, e = orig_range(line, col, range)
                if vim.bo.filetype == 'typst' then
                    -- Extend keyword range backwards through ':' segments.
                    -- e.g. for @fig:my| → extends from "my" to "fig:my"
                    while s > 0 do
                        -- line:byte(s) is Lua 1-indexed = 0-indexed s-1, the char before keyword
                        if line:byte(s) ~= 58 then break end -- 58 = ':'
                        local ps = orig_range(line, s - 1, range)
                        if ps >= s - 1 then break end -- no keyword chars before ':'
                        s = ps
                    end
                end
                return s, e
            end
        end,
    },
}
