local util = require "utils/init"

local M = {}

---Source of a treesitter query, concatenated from the files nvim would load for
---it (`vim.treesitter.query.get_files`), in that order. Raises if a file can't
---be read.
---@param lang string Language/directory name under queries/
---@param query_name string Query name without .scm extension
---@return string source "" if no file matches
function M.read_query(lang, query_name)
    local sources = vim.tbl_map(function(file)
        local text, err = util.readtext(file)
        return text or error(err)
    end, vim.treesitter.query.get_files(lang, query_name))
    return table.concat(sources, '\n')
end

---The deepest language tree containing a position, injected ones included.
---@param buf integer
---@param pos [integer, integer] (row, col), 0-indexed
---@return vim.treesitter.LanguageTree|nil lang_tree nil when the buffer has no parser
function M.lang_tree_at(buf, pos)
    local parser = vim.treesitter.get_parser(buf, nil, { error = false })
    return parser and parser:language_for_range { pos[1], pos[2], pos[1], pos[2] }
end

---The byte after a node in its source: "\n" at the end of a line that is not
---the last, "" at the end of the source.
---@param node TSNode
---@param source integer|string buffer or string
---@return string
function M.byte_after(node, source)
    local row, col, byte = node:end_()
    if type(source) == "string" then return source:sub(byte + 1, byte + 1) end
    local lines = vim.api.nvim_buf_get_lines(source, row, row + 2, false)
    local char = (lines[1] or ""):sub(col + 1, col + 1)
    return (char == "" and lines[2]) and "\n" or char
end

---Matches of the `textobjects` query of one language tree that intersect a
---range of rows, each as the ranges
---of its captures among `captures`, with directives such as `#offset!`
---applied. A capture of several nodes spans the first to the last. Trees of
---other languages, parent or injected, are not searched.
---@param lang_tree vim.treesitter.LanguageTree of a buffer
---@param captures string[] capture names without `@`, e.g. "comment.outer"
---@param start integer first row, 0-indexed
---@param stop integer row after the last, 0-indexed
---@return table<string, Range4>[] matches ranges by capture name, 0-indexed, end exclusive; a match without any of `captures` is left out
function M.capture_matches(lang_tree, captures, start, stop)
    local query = vim.treesitter.query.get(lang_tree:lang(), "textobjects")
    if not query then return {} end
    local buf = lang_tree:source() --[[@as integer]]
    local matches = {}
    for _, tree in ipairs(lang_tree:trees()) do
        for _, match, metadata in query:iter_matches(tree:root(), buf, start, stop) do
            local ranges = {}
            for id, nodes in pairs(match) do
                if vim.list_contains(captures, query.captures[id]) then
                    local first = vim.treesitter.get_range(nodes[1], buf, metadata[id])
                    local last = vim.treesitter.get_range(nodes[#nodes], buf, metadata[id])
                    ranges[query.captures[id]] = { first[1], first[2], last[4], last[5] }
                end
            end
            if next(ranges) then matches[#matches + 1] = ranges end
        end
    end
    return matches
end

---Whether range `outer` contains range `inner`. An empty `inner` (a point)
---is contained when it is at or after the start of `outer` and before its end.
---@param outer Range4 0-indexed, end exclusive
---@param inner Range4 0-indexed, end exclusive
---@return boolean
function M.contains(outer, inner)
    local starts_inside = not util.before(inner[1], inner[2], outer[1], outer[2])
    if inner[1] == inner[3] and inner[2] == inner[4] then
        return starts_inside and util.before(inner[1], inner[2], outer[3], outer[4])
    end
    return starts_inside and not util.before(outer[3], outer[4], inner[3], inner[4])
end

---The `n`-th smallest of the ranges that contain a reference range. Equal
---ranges count once. The containing ranges are assumed nested, as the ranges
---of tree-sitter nodes are.
---@param ranges Range4[] 0-indexed, end exclusive
---@param reference Range4 0-indexed, end exclusive; empty for a point
---@param n integer 1 for the smallest
---@return integer|nil index into `ranges`; nil when fewer than `n` distinct ranges contain `reference`
function M.nth_enclosing(ranges, reference, n)
    local enclosing = vim.tbl_filter(function(i) return M.contains(ranges[i], reference) end,
        vim.tbl_keys(ranges))
    table.sort(enclosing, function(i, j)
        local a, b = ranges[i], ranges[j]
        if a[1] ~= b[1] or a[2] ~= b[2] then return util.before(b[1], b[2], a[1], a[2]) end
        return util.before(a[3], a[4], b[3], b[4])
    end)
    local distinct = {}
    for _, i in ipairs(enclosing) do
        if not vim.deep_equal(ranges[i], ranges[distinct[#distinct]]) then distinct[#distinct + 1] = i end
    end
    return distinct[n]
end

---The first whole-word match of a word in the code fence contents of a
---markdown buffer, in document order. Word boundaries (`/\<`, `/\>`) follow
---the 'iskeyword' of `keyword_buf`.
---@param buf integer markdown buffer
---@param word string matched literally
---@param keyword_buf integer
---@return Range4|nil range 0-based, end exclusive; nil without a match
function M.find_in_code_fences(buf, word, keyword_buf)
    local root = vim.treesitter.get_parser(buf, "markdown"):parse()[1]:root()
    local query = vim.treesitter.query.parse("markdown", "(code_fence_content) @content")
    local pattern = [[\V\<]] .. vim.fn.escape(word, [[\]]) .. [[\>]]
    return vim.api.nvim_buf_call(keyword_buf, function()
        for _, node in query:iter_captures(root, buf) do
            local start_row, start_col, end_row, end_col = node:range()
            local lines = vim.api.nvim_buf_get_text(buf, start_row, start_col, end_row, end_col, {})
            for i, line in ipairs(lines) do
                local _, first, last = unpack(vim.fn.matchstrpos(line, pattern))
                if first >= 0 then
                    local row = start_row + i - 1
                    local offset = i == 1 and start_col or 0
                    return { row, offset + first, row, offset + last }
                end
            end
        end
    end)
end

---@type table<string, true>|nil
local filetype_set

---The filetypes with a syntax, indent or ftplugin file on 'runtimepath'.
---Cached, as listing them takes about 6 ms, until 'runtimepath' changes.
---@return table<string, true> filetypes
local function existing_filetypes()
    if not filetype_set then
        filetype_set = {}
        for _, ft in ipairs(vim.fn.getcompletion("", "filetype")) do filetype_set[ft] = true end
    end
    return filetype_set
end
vim.api.nvim_create_autocmd("OptionSet", {
    pattern = "runtimepath",
    group = vim.api.nvim_create_augroup("utils.treesitter.filetypes", {}),
    callback = function() filetype_set = nil end,
})

---The value of a string buffer option at a position, for the language there.
---This is the `vim.filetype.get_option` value for the filetype of the deepest
---language tree at the position whose language maps to an existing filetype
---(one with a syntax, indent or ftplugin file), e.g. `tex` for `latex`.
---Languages without such a filetype, e.g. `luadoc`, are skipped. When no
---language tree qualifies, it is the buffer's value.
---@param buf integer
---@param pos [integer, integer] (row, col), 0-indexed
---@param name string option name, e.g. "comments"
---@return string value
function M.option_at(buf, pos, name)
    local lang_tree = M.lang_tree_at(buf, pos)
    while lang_tree do
        for _, ft in ipairs(vim.treesitter.language.get_filetypes(lang_tree:lang())) do
            if existing_filetypes()[ft] then
                return vim.filetype.get_option(ft, name) --[[@as string]]
            end
        end
        lang_tree = lang_tree:parent()
    end
    return vim.bo[buf][name]
end

---The 'commentstring' at a position: the `bo.commentstring` metadata of the
---narrowest capture at the position that has it, else `option_at`. Unlike
---`gc` (`get_commentstring` in `$VIMRUNTIME/lua/vim/_comment.lua`), a
---language without a filetype does not give the global value.
---@param buf integer
---@param pos [integer, integer] (row, col), 0-indexed
---@return string commentstring
function M.commentstring_at(buf, pos)
    local captures = vim.treesitter.get_captures(buf, pos)
    for i = #captures, 1, -1 do
        local id, metadata = captures[i].id, captures[i].metadata
        local commentstring = metadata["bo.commentstring"]
            or metadata[id] and metadata[id]["bo.commentstring"]
        if commentstring then return commentstring end
    end
    return M.option_at(buf, pos, "commentstring")
end

---Climb from `start` (default: node under the cursor) to the nearest ancestor
---satisfying `match`. `match` is either a node-type string, or a predicate
---returning a truthy value; the returned value is that predicate's result (a
---bare type string yields the matching node), so this doubles as an extractor.
---@param match string|fun(node: TSNode): any
---@param start TSNode|nil
---@return any
function M.ancestor(match, start)
    local pred = match
    if type(match) == "string" then
        pred = function(n) return n:type() == match and n or nil end
    end
    local node = start or vim.treesitter.get_node()
    while node do
        local result = pred(node)
        if result then return result end
        node = node:parent()
    end
end

---Advance `n` bytes forward from a start position through `text`, tracking
---(row, col, byte). Newline-aware: `\n` increments the row and resets the
---byte-column to 0. All coordinates are 0-indexed, matching `TSNode:range(true)`.
---@param text string
---@param n integer bytes to advance
---@param row integer
---@param col integer byte-column
---@param byte integer byte offset
---@return integer row
---@return integer col
---@return integer byte
local function advance_bytes(text, n, row, col, byte)
    for i = 1, n do
        if text:byte(i) == 0x0a then
            row = row + 1
            col = 0
        else
            col = col + 1
        end
        byte = byte + 1
    end
    return row, col, byte
end

---Query directive `(#trim! @cap PREFIX_BYTES SUFFIX_BYTES)`.
---Trims PREFIX_BYTES from the start and SUFFIX_BYTES from the end of @cap, then
---sets metadata.range to a (row, col, byte) triple consistent across all three
---coordinates. Both ends are computed by a newline-aware forward walk, so the
---range stays valid when the node spans lines — or when error recovery of an
---unterminated string ends the node at column 0, where `#offset!`'s naive
---(row+drow, col+dcol) arithmetic would emit a negative column and crash
---`set_included_ranges` ("Range value out of bounds"). Both walks are clamped to
---the node's own bytes, so trimming more than the node holds yields a
---zero-length range at the trim start — an empty injected region — rather than a
---range reaching past the node.
---@param match table<integer, TSNode[]>
---@param _ integer pattern index (unused)
---@param source integer|string buffer or string
---@param pred any[]
---@param metadata vim.treesitter.query.TSMetadata
function M.trim_directive(match, _, source, pred, metadata)
    local capture_id = pred[2]
    local prefix_bytes = tonumber(pred[3]) or 0
    local suffix_bytes = tonumber(pred[4]) or 0
    local node = (match[capture_id] or {})[1]
    if not node then return end
    local sr, sc, sb = node:range(true)
    local text = vim.treesitter.get_node_text(node, source)
    local prefix = math.min(prefix_bytes, #text)
    local keep = math.max(#text - suffix_bytes, prefix)
    local new_sr, new_sc, new_sb = advance_bytes(text, prefix, sr, sc, sb)
    local new_er, new_ec, new_eb = advance_bytes(text, keep, sr, sc, sb)
    if not metadata[capture_id] then metadata[capture_id] = {} end
    metadata[capture_id].range = { new_sr, new_sc, new_sb, new_er, new_ec, new_eb }
end

---Query directive `(#inject-by-ext! @dest)` — set `injection.language` from the
---file extension of @dest (a heredoc redirect destination). Resolves extension
---→ filetype (`vim.filetype.match`) → parser language
---(`vim.treesitter.language.get_lang`, which honours the sh/bash → zsh
---registrations). Surrounding quotes on the destination are stripped first.
---Unknown extensions leave `injection.language` unset, so the capture is
---ignored and the base heredoc-tag injection (`<<LUA ... LUA`) still applies.
---@param match table<integer, TSNode[]>
---@param _ integer pattern index (unused)
---@param source integer|string buffer or string
---@param pred any[]
---@param metadata vim.treesitter.query.TSMetadata
function M.inject_by_ext_directive(match, _, source, pred, metadata)
    local capture_id = pred[2]
    local node = (match[capture_id] or {})[1]
    if not node then return end
    local dest = vim.treesitter.get_node_text(node, source)
    dest = dest:gsub("^['\"]", ""):gsub("['\"]$", "")
    local ft = vim.filetype.match({ filename = dest })
    if not ft then return end
    metadata["injection.language"] = vim.treesitter.language.get_lang(ft) or ft
end

---Basename of `node`'s text — any leading `dir/` components stripped, so
---`.venv/bin/python` yields `python`.
---@param node TSNode
---@param source integer|string buffer or string
---@return string
local function basename(node, source)
    return (vim.treesitter.get_node_text(node, source):gsub(".*/", ""))
end

---Interpreter basename → { command-flag char, injection language }. The `char`
---is the getopt command flag that makes the interpreter read its next arg as
---code (`-c` for shells/python, `-e` for julia/node/lua/R); it gates against a
---flag that merely ends in the same letter on an unrelated command.
---@type table<string, { char: string, lang: string }>
local INTERPRETERS = {
    python  = { char = "c", lang = "python" },
    python3 = { char = "c", lang = "python" },
    sh      = { char = "c", lang = "zsh" },
    bash    = { char = "c", lang = "zsh" },
    zsh     = { char = "c", lang = "zsh" },
    julia   = { char = "e", lang = "julia" },
    perl    = { char = "e", lang = "perl" },
    node    = { char = "e", lang = "javascript" },
    lua     = { char = "e", lang = "lua" },
    R       = { char = "e", lang = "r" },
    Rscript = { char = "e", lang = "r" },
    gnuplot = { char = "e", lang = "gnuplot" },
}

---Walk backward from `node` over `-`-prefixed tokens (flags and the bare `-`
---stdin marker) to the interpreter token, and return its INTERPRETERS entry (or
---nil if no non-flag token is reached or its basename is off-table). `node` is
---the token adjacent to the code: a `-c`/`-e` flag's previous sibling, or a
---command's last argument.
---@param node TSNode|nil
---@param source integer|string buffer or string
---@return { char: string, lang: string }|nil
local function resolve_interp(node, source)
    while node and vim.treesitter.get_node_text(node, source):sub(1, 1) == "-" do
        node = node:prev_named_sibling()
    end
    if not node then return end
    return INTERPRETERS[basename(node, source)]
end

---Commands that run another command named by their first non-option argument.
---@type table<string, true>
local WRAPPERS = {
    command = true, builtin = true, exec = true, eval = true,
    nohup = true, setsid = true, time = true,
    sudo = true, doas = true, env = true, xargs = true,
    timeout = true, nice = true, ionice = true, stdbuf = true, unbuffer = true,
}

---True when `node` could name a command — false for the tokens a wrapper puts
---before the wrapped name: options, a `timeout`/`nice` numeric argument, and
---`env`-style `NAME=value` assignments.
---@param node TSNode
---@param source integer|string buffer or string
---@return boolean
local function may_be_command(node, source)
    if node:type() == "number" then return false end
    local text = vim.treesitter.get_node_text(node, source)
    return text:sub(1, 1) ~= "-" and text:match("^[%w_]+=") == nil
end

---Resolve the command a token actually invokes, seeing through wrapper
---prefixes: `command grep`, `sudo grep`, `env A=1 grep` and `timeout 5 grep`
---all resolve to the `grep` node. This is the forward counterpart of
---`resolve_interp`, which walks *backward* to the interpreter.
---
---tree-sitter-zsh keeps wrapped commands flat — the wrapper is the
---`command_name` and the wrapped command an ordinary `word` argument — so the
---walk advances over named siblings to the first that `may_be_command`, and
---repeats while that token is itself a wrapper.
---
---May return a token that is no command at all: the walk holds no per-wrapper
---knowledge of which options take a value, so `sudo -u me grep` yields `me` and
---`timeout 5s grep` yields `5s`. Such a token matches no command name, so
---name-based tests fail closed rather than matching the wrong command. Preserve
---that property when extending WRAPPERS.
---@param node TSNode a `command_name` or argument token
---@param source integer|string buffer or string
---@return TSNode
local function effective_command(node, source)
    while WRAPPERS[basename(node, source)] do
        local arg = node:next_named_sibling()
        while arg and not may_be_command(arg, source) do
            arg = arg:next_named_sibling()
        end
        if not arg then return node end
        node = arg
    end
    return node
end

---Query directive `(#inject-interp! @flag)` — resolve an interpreter injection
---from the command flag adjacent to the injected string, in O(1) concurrent
---partial matches. A floating `@_interp` capture is O(command length) and
---silently starves the injection out past tree-sitter's match_limit (256) on
---long commands.
---
---1. Flag-shape gate: @flag must be a single-dash cluster (`-…`, not `--long`)
---   whose last char is a command char (`c`/`e`). This subsumes plain `-c`/`-e`
---   and clusters where the command flag is last (`-lc`, `-uc`).
---2. Backward walk: from @flag, skip `-`-prefixed flags and take the first
---   non-flag token (an argument word or the command_name) as the interpreter.
---   Handles every wrapper/prefix uniformly (`uv run python -c`,
---   `timeout 180 python3 -u -c`, `env -i bash -c`).
---3. Table lookup: set `injection.language` iff the interpreter basename is in
---   INTERPRETERS and its `char` matches the flag's command char. Otherwise
---   leave it unset — the capture is ignored (same contract as
---   `#inject-by-ext!`), letting `nvim -c` / `grep -e` fall through.
---@param match table<integer, TSNode[]>
---@param _ integer pattern index (unused)
---@param source integer|string buffer or string
---@param pred any[]
---@param metadata vim.treesitter.query.TSMetadata
function M.inject_interp_directive(match, _, source, pred, metadata)
    local node = (match[pred[2]] or {})[1]
    if not node then return end
    local flag = vim.treesitter.get_node_text(node, source)
    if flag:sub(1, 1) ~= "-" or flag:sub(2, 2) == "-" then return end
    local cmd_char = flag:sub(-1)
    if cmd_char ~= "c" and cmd_char ~= "e" then return end
    local interp = resolve_interp(node:prev_named_sibling(), source)
    if interp and interp.char == cmd_char then
        metadata["injection.language"] = interp.lang
    end
end

---Query directive `(#inject-interp-cmd! @cmd)` — like `#inject-interp!` but for
---an interpreter that reads its code from stdin via a heredoc, with no flag
---(`gnuplot <<GP … GP`, `python <<EOF … EOF`, `uv run python - <<EOF … EOF`).
---@cmd is the whole interpreter (command) node. The interpreter may be wrapped
---(`uv run python`) and/or trailed by a bare `-` stdin marker and flags
---(`python -u -`), so walk backward skipping `-`-prefixed tokens (flags and the
---bare `-`) to the interpreter token — the same backward walk as
---`#inject-interp!`, but anchored on the first bare `-` or, without one, the
---command's last argument rather than a `-c`/`-e` flag. Tokens after the `-` are
---the script's own argv (`python3 - $f`), so they never name the interpreter.
---Resolves that token's basename in the INTERPRETERS
---table and sets `injection.language` to its `lang` (the `char` command flag is
---irrelevant here). An off-table interpreter leaves the language unset, so the
---capture is ignored (same contract as `#inject-by-ext!`).
---@param match table<integer, TSNode[]>
---@param _ integer pattern index (unused)
---@param source integer|string buffer or string
---@param pred any[]
---@param metadata vim.treesitter.query.TSMetadata
function M.inject_interp_cmd_directive(match, _, source, pred, metadata)
    local node = (match[pred[2]] or {})[1]
    if not node then return end
    local anchor = node:named_child(node:named_child_count() - 1)
    for child in node:iter_children() do
        if child:named() and vim.treesitter.get_node_text(child, source) == "-" then
            anchor = child
            break
        end
    end
    local interp = resolve_interp(anchor, source)
    if interp then metadata["injection.language"] = interp.lang end
end

---Query predicate `(#command-is? @cap "name" ...)` — true when the command @cap
---invokes is one of the listed names. @cap is a `(command_name)` node. Wrapper
---prefixes are resolved first (`effective_command`, so `sudo grep` counts as
---`grep`), then the basename is compared, so a path-prefixed command such as
---`.venv/bin/python` or `/usr/bin/python3` matches the bare name.
---@param match table<integer, TSNode[]>
---@param _ integer pattern index (unused)
---@param source integer|string buffer or string
---@param pred any[]
---@return boolean
function M.command_is(match, _, source, pred)
    for _, node in ipairs(match[pred[2]] or {}) do
        local name = basename(effective_command(node, source), source)
        for i = 3, #pred do
            if name == pred[i] then return true end
        end
    end
    return false
end

---Query predicate `(#arg-after? @cap @cmd N)` — true when @cap is at least the
---Nth argument (1-indexed) of the command @cmd invokes. @cmd is a
---`(command_name)` node; wrapper prefixes are resolved first
---(`effective_command`), so the wrapper's own tokens do not fill argument slots
---and `sudo sqlite3 db 'sql'` counts `db` as argument 1 exactly as the
---unwrapped form does. Options count as arguments — the point is to require
---*some* preceding argument, not to model any command's option grammar.
---@param match table<integer, TSNode[]>
---@param _ integer pattern index (unused)
---@param source integer|string buffer or string
---@param pred any[]
---@return boolean
function M.arg_after(match, _, source, pred)
    local caps, cmds = match[pred[2]], match[pred[3]]
    if not caps or not caps[1] or not cmds or not cmds[1] then return false end
    local arg = effective_command(cmds[1], source):next_named_sibling()
    for _ = 2, tonumber(pred[4]) or 1 do
        if not arg then return false end
        arg = arg:next_named_sibling()
    end
    if not arg then return false end
    local _, _, cap_byte = caps[1]:start()
    local _, _, arg_byte = arg:start()
    return cap_byte >= arg_byte
end

---Query predicate `(#has-arg? @cmd "word" ...)` — true when any argument of the
---command @cmd invokes is exactly one of the listed words, at any position.
---@cmd is a `(command_name)` node; wrapper prefixes are resolved first
---(`effective_command`). The query-side equivalent, a floating
---`argument: (word) @_w`, is O(command length) in concurrent partial matches and
---starves every pattern past tree-sitter's match_limit on long commands.
---@param match table<integer, TSNode[]>
---@param _ integer pattern index (unused)
---@param source integer|string buffer or string
---@param pred any[]
---@return boolean
function M.has_arg(match, _, source, pred)
    local node = (match[pred[2]] or {})[1]
    if not node then return false end
    local words = { unpack(pred, 3) }
    local arg = effective_command(node, source):next_named_sibling()
    while arg do
        if vim.list_contains(words, vim.treesitter.get_node_text(arg, source)) then
            return true
        end
        arg = arg:next_named_sibling()
    end
    return false
end

---A pattern-matching command's argument grammar and its regex dialects, both
---taken from the command's own `--help`. `value_chars` are the short flags that
---take a value and `value_flags` the long flags whose value may be a separate
---token — the `--flag=value` form needs no entry, and grep's `--color[=WHEN]` is
---absent because an optional-argument flag only ever takes an attached value.
---`flavours` maps a matcher flag to the dialect it selects,
---`default_flavour` is the dialect with no such flag given. All four are
---per-command because the same letter differs between them: `-E` is grep's
---extended-regexp but rg's `--encoding`, which takes a value.
---@class MatcherSpec
---@field value_chars string
---@field value_flags string[]
---@field flavours table<string, string>
---@field default_flavour string

---@type MatcherSpec
local GREP = {
    value_chars = "efmABCDd",
    value_flags = { "--regexp", "--file", "--max-count", "--binary-files",
        "--devices", "--directories", "--include", "--exclude", "--exclude-dir",
        "--exclude-from", "--label", "--group-separator", "--after-context",
        "--before-context", "--context" },
    flavours = {
        ["-E"] = "ere", ["--extended-regexp"] = "ere",
        ["-G"] = "bre", ["--basic-regexp"] = "bre",
        ["-P"] = "pcre", ["--perl-regexp"] = "pcre",
        ["-F"] = "fixed", ["--fixed-strings"] = "fixed",
    },
    default_flavour = "bre",
}

---@type table<string, MatcherSpec>
local MATCHERS = {
    grep = GREP,
    ggrep = GREP,
    egrep = vim.tbl_deep_extend("force", GREP, { default_flavour = "ere" }),
    fgrep = vim.tbl_deep_extend("force", GREP, { default_flavour = "fixed" }),
    rg = {
        value_chars = "efEmjgdtTABCMr",
        value_flags = { "--regexp", "--file", "--glob", "--iglob", "--type",
            "--type-not", "--type-add", "--type-clear", "--ignore-file",
            "--replace", "--max-count", "--max-depth", "--max-columns",
            "--max-filesize", "--threads", "--encoding", "--engine", "--pre",
            "--pre-glob", "--sort", "--sortr", "--color", "--colors",
            "--after-context", "--before-context", "--context",
            "--context-separator", "--field-context-separator",
            "--field-match-separator", "--path-separator", "--hyperlink-format",
            "--hostname-bin", "--generate", "--dfa-size-limit",
            "--regex-size-limit" },
        flavours = { ["-F"] = "fixed", ["--fixed-strings"] = "fixed" },
        -- rg's default engine is Rust regex, not PCRE: it rejects the
        -- lookaround and backreferences the grammar parses happily. Colouring
        -- a construct rg would refuse is the lesser evil over not colouring.
        default_flavour = "pcre",
    },
}

---Flags whose value is a pattern, and flags that source the patterns elsewhere
---so that no positional argument is one.
local PATTERN_FLAGS = { ["-e"] = true, ["--regexp"] = true }
local FILE_FLAGS = { ["-f"] = true, ["--file"] = true }

---One parsed argument. `flag` is nil for a positional. `value` is the token
---holding the argument's payload — the positional itself, the separate token a
---flag's value lives in, or the flag's own token when the value is attached to
---it (`-e'a+'`, `--regexp='a+'`) — and nil for a flag that takes no value.
---@class GetoptArg
---@field flag? string
---@field value? TSNode

---Parse the arguments following `cmd` getopt-style, in left-to-right order:
---single-dash clusters are split, so `-qE` yields `-q` then `-E`, and `--`
---switches the remainder to positional. Holds no knowledge of what any flag
---means beyond `spec`.
---@param cmd TSNode the command token the arguments follow — `effective_command`'s
---result, so a wrapper's own tokens fill no argument slot
---@param source integer|string buffer or string
---@param spec MatcherSpec
---@return GetoptArg[]
local function getopt(cmd, source, spec)
    local node = cmd:next_named_sibling()
    local args = {}
    local positional_only = false
    while node do
        local token = node
        node = node:next_named_sibling()
        local text = vim.treesitter.get_node_text(token, source)
        local long = text:match("^%-%-[%w-]+")
        if positional_only or not text:match("^%-.") then
            args[#args + 1] = { value = token }
        elseif text == "--" then
            positional_only = true
        elseif long then
            if text:sub(#long + 1, #long + 1) == "=" then
                args[#args + 1] = { flag = long, value = token }
            elseif vim.list_contains(spec.value_flags, long) then
                args[#args + 1] = { flag = long, value = node }
                node = node and node:next_named_sibling()
            else
                args[#args + 1] = { flag = long }
            end
        else
            for i = 2, #text do
                local char = text:sub(i, i)
                if not spec.value_chars:find(char, 1, true) then
                    args[#args + 1] = { flag = "-" .. char }
                elseif i < #text then
                    args[#args + 1] = { flag = "-" .. char, value = token }
                    break
                else
                    args[#args + 1] = { flag = "-" .. char, value = node }
                    node = node and node:next_named_sibling()
                    break
                end
            end
        end
    end
    return args
end

---True when `node` is the payload of argument token `token`: either the token
---itself, or its quoted child for an attached value (`--regexp='a+'`), which
---tree-sitter-zsh parses as `concatenation(word, raw_string)`.
---@param token TSNode|nil
---@param node TSNode
---@return boolean
local function holds(token, node)
    if not token then return false end
    local parent = node:parent()
    return token:equal(node) or (parent ~= nil and token:equal(parent))
end

---True when `node` holds one of the patterns among `args`: the value of
---`-e`/`--regexp`, or the first positional argument when neither those nor
---`-f`/`--file` supplied the patterns.
---@param args GetoptArg[]
---@param node TSNode
---@return boolean
local function is_pattern_arg(args, node)
    local positional
    local from_flag = false
    for _, arg in ipairs(args) do
        if not arg.flag then
            positional = positional or arg.value
        elseif PATTERN_FLAGS[arg.flag] then
            if holds(arg.value, node) then return true end
            from_flag = true
        elseif FILE_FLAGS[arg.flag] then
            from_flag = true
        end
    end
    return not from_flag and holds(positional, node)
end

---The regex dialect `args` select. The last matcher flag wins; GNU grep rejects
---two conflicting ones outright, so the order is moot.
---@param args GetoptArg[]
---@param spec MatcherSpec
---@return string
local function matcher_flavour(args, spec)
    local flavour = spec.default_flavour
    for _, arg in ipairs(args) do
        local selected = arg.flag and spec.flavours[arg.flag]
        if selected then flavour = selected end
    end
    return flavour
end

---True when the `regex` grammar reads `text` the way `flavour` does. The
---grammar models PCRE/ECMAScript syntax (its README also claims POSIX, but the
---only POSIX-specific rule is `[[:alpha:]]`, which every dialect shares) and so
---diverges along two axes, both silently — it reports no error either way:
---
---* `\d`/`\D`/`\p`/`\P` are literal to grep in both BRE and ERE (`ggrep -E '\d'`
---  warns "stray \ before d" and matches `d`), yet the grammar emits
---  `character_class_escape`. Only `grep -P` and rg genuinely have them. The
---  rest of PCRE's letter escapes (`\h`, `\A`, `\z`, `\R`, …) are exempt: the
---  grammar renders them as an inert `identity_escape`, which is grep's reading
---  too — the same agreement that makes GNU's `\<`/`\>` safe.
---* BRE spells grouping, alternation and the `+ ? {…}` quantifiers with a
---  backslash, so `\(ab\)\+` is a group in BRE but three inert escapes to the
---  grammar, while `(ab)+` is literal in BRE and a group to the grammar. `^`
---  anchors only at the start and `$` only at the end, so `a^b` is literal in
---  BRE and an assertion to the grammar. Bracket expressions are exempt on both
---  counts — `[^:]` negates and `[+]` is literal in either reading — so they are
---  masked rather than removed, which keeps the anchor positions intact.
---
---`fixed` never matches — the pattern is not a regex at all.
---@param flavour string
---@param text string pattern with its quotes stripped
---@return boolean
local function grammar_models_flavour(flavour, text)
    if flavour == "fixed" then return false end
    -- An escaped backslash is a literal one, not the escape of what follows.
    local escapes = text:gsub("\\\\", "")
    if flavour ~= "pcre" and escapes:find("\\[dDpP]") then return false end
    if flavour == "bre" then
        local bare = text:gsub("%[%^?%]?[^%]]*%]",
            function(s) return ("x"):rep(#s) end)
        if bare:find("[(){}+?|]") then return false end
        if bare:sub(2):find("%^") or bare:sub(1, -2):find("%$") then return false end
    end
    return true
end

---Query predicate `(#regex-pattern? @cap)` — true when @cap is a pattern
---argument of a grep-family command and the `regex` parser reads it the way
---that command does. Gates in order: the command must be in MATCHERS (so this
---fails closed for every other command and no `#command-is?` need repeat the
---list), @cap must sit in a pattern slot rather than being a glob, filename or
---context value, the dialect in effect must be one the grammar models, and the
---pattern must parse at all. That last gate rejects what the grammar cannot
---read (`*foo`, an empty pattern, an unexpanded `${var}`) and is not subsumed
---by the dialect tests — `\d` and `a^b` parse cleanly, just wrongly.
---
---The parser is loaded through `language.add`, which reports a missing one
---instead of raising: an error thrown from a predicate propagates out of
---`parser:parse()` and leaves the whole buffer unhighlighted, which is far more
---than this injection is worth.
---@param match table<integer, TSNode[]>
---@param _ integer pattern index (unused)
---@param source integer|string buffer or string
---@param pred any[]
---@return boolean
function M.is_regex_pattern(match, _, source, pred)
    local node = (match[pred[2]] or {})[1]
    if not node then return false end
    local invocation = M.ancestor("command", node)
    local name = invocation and invocation:field("name")[1]
    if not name then return false end
    local cmd = effective_command(name, source)
    local spec = MATCHERS[basename(cmd, source)]
    if not spec then return false end
    local args = getopt(cmd, source, spec)
    if not is_pattern_arg(args, node) then return false end
    local text = vim.treesitter.get_node_text(node, source)
        :gsub("^['\"]", ""):gsub("['\"]$", "")
    if not grammar_models_flavour(matcher_flavour(args, spec), text) then
        return false
    end
    local ok, err = vim.treesitter.language.add("regex")
    if not ok then
        vim.notify_once("no regex injection: " .. tostring(err), vim.log.levels.WARN)
        return false
    end
    return not vim.treesitter.get_string_parser(text, "regex")
        :parse()[1]:root():has_error()
end

---Query directive `(#unquote! @cap)` — narrow @cap to its content when its text
---is wrapped in double quotes, and leave it as it is otherwise. That is
---`(#trim! @cap 1 1)` conditioned on the quotes being there, for a node type
---whose text may or may not carry them — a csv/tsv cell.
---
---A `""` inside the quotes stands for one quote and stays doubled: a range
---selects buffer text and cannot rewrite it.
---@param match table<integer, TSNode[]>
---@param pattern integer pattern index
---@param source integer|string buffer or string
---@param pred any[]
---@param metadata vim.treesitter.query.TSMetadata
function M.unquote_directive(match, pattern, source, pred, metadata)
    local node = (match[pred[2]] or {})[1]
    if not node then return end
    local text = vim.treesitter.get_node_text(node, source)
    if #text < 2 or text:sub(1, 1) ~= '"' or text:sub(-1) ~= '"' then return end
    M.trim_directive(match, pattern, source, { pred[1], pred[2], 1, 1 }, metadata)
end

---Query directive `(#head! @cap N)` — narrow @cap to its first N bytes.
---Assumes the first N bytes do not span a newline.
---@param match table<integer, TSNode[]>
---@param _ integer pattern index (unused)
---@param _source integer|string buffer or string (unused)
---@param pred any[]
---@param metadata vim.treesitter.query.TSMetadata
function M.head_directive(match, _, _source, pred, metadata)
    local capture_id = pred[2]
    local n = tonumber(pred[3]) or 1
    local node = (match[capture_id] or {})[1]
    if not node then return end
    local sr, sc, sb = node:range(true)
    if not metadata[capture_id] then metadata[capture_id] = {} end
    metadata[capture_id].range = { sr, sc, sb, sr, sc + n, sb + n }
end

---Query directive `(#tail! @cap N)` — narrow @cap to its last N bytes.
---Assumes the last N bytes do not span a newline.
---@param match table<integer, TSNode[]>
---@param _ integer pattern index (unused)
---@param _source integer|string buffer or string (unused)
---@param pred any[]
---@param metadata vim.treesitter.query.TSMetadata
function M.tail_directive(match, _, _source, pred, metadata)
    local capture_id = pred[2]
    local n = tonumber(pred[3]) or 1
    local node = (match[capture_id] or {})[1]
    if not node then return end
    local _, _, _, er, ec, eb = node:range(true)
    if not metadata[capture_id] then metadata[capture_id] = {} end
    metadata[capture_id].range = { er, ec - n, eb - n, er, ec, eb }
end

return M
