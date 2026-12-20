--- English Wikipedia client: title queries, disambiguation meanings, article
--- HTML and article URLs. Responses are cached in stdpath('cache')/wikipedia/
--- for 30 days, also the answer that a title has no article.
--- The requesting functions are async (vim.async): they run in a task and
--- raise an error message on failure. The caller sets the timeout:
--- vim.async.timeout and Task:close() close the open request, Task:wait(ms)
--- only stops waiting and leaves the request open until the task is closed.

local paths = require "utils.paths"

local async = vim.async

local M = {}

local HOST = "en.wikipedia.org"
local MOBILE_HOST = "en.m.wikipedia.org"
local REST_HTML = "https://" .. HOST .. "/api/rest_v1/page/html/"
local USER_AGENT = "nvim-wikipedia-client/1.0"
-- Seconds.
local MAX_AGE = 30 * 24 * 3600
-- Titles per action=query request, the API limit for clients without the
-- apihighlimits right.
local MAX_TITLES = 50

---@class wikipedia.Page
---@field title string canonical title, after normalization and redirect
---@field redirect boolean whether the queried title is a redirect
---@field disambiguation boolean
---@field extract string plain text of the introduction

---@class wikipedia.Meaning
---@field title? string the linked article the line starts with
---@field text string the line of the disambiguation page

--- The cache file for `key` in the cache's `kind` directory.
---@param kind string subdirectory, e.g. "query"
---@param key string any string, e.g. a title
---@param ext string file extension without the dot
---@return string path
function M.cache_path(kind, key, ext)
    return vim.fs.joinpath(vim.fn.stdpath("cache"), "wikipedia", kind, paths.cache_name(key) .. "." .. ext)
end

--- Whether the cache file `path` exists and is younger than 30 days.
---@param path string
---@return boolean
function M.is_fresh(path)
    local stat = vim.uv.fs_stat(path)
    return stat ~= nil and os.time() - stat.mtime.sec < MAX_AGE
end

--- Replace `path` with a file that `fill(tmp)` writes at the path `tmp`, a
--- new temporary file in the same directory, so a reader never sees a
--- partial file. Creates the parent directories. When `fill` raises, also when
--- its task is closed, removes `tmp` and raises the same error.
---@param path string
---@param fill fun(tmp: string) may be async
local function replace_file(path, fill)
    vim.fn.mkdir(vim.fs.dirname(path), "p")
    local fd, tmp = assert(vim.uv.fs_mkstemp(path .. ".XXXXXX"))
    vim.uv.fs_close(fd)
    local ok, err = pcall(fill, tmp)
    if not ok then
        os.remove(tmp)
        error(err, 0)
    end
    assert(vim.uv.fs_rename(tmp, path))
end

--- Replace `path` with a file that holds `text` (see replace_file).
---@param path string
---@param text string
local function write(path, text)
    replace_file(path, function(tmp)
        local file = assert(io.open(tmp, "wb"))
        file:write(text)
        file:close()
    end)
end

--- Whether `title` can name a page: not empty and without '|', which
--- separates titles in a request.
---@param title string
---@return boolean
local function is_valid_title(title)
    return title ~= "" and not title:find("|", 1, true)
end

--- The decoded JSON of a fresh cache file, or nil.
---@param path string
---@return any|nil
local function read_cached(path)
    if not M.is_fresh(path) then return nil end
    return vim.json.decode(vim.fn.readblob(path))
end

--- GET `url`. Raises the error message of a failed request, after the URL.
---@async
---@param url string
---@param outpath string|nil file to write the body to, instead of returning it
---@return string body empty with `outpath`
local function get(url, outpath)
    local headers = { ["User-Agent"] = USER_AGENT }
    local err, res = async.await(3, vim.net.request, url, { headers = headers, outpath = outpath })
    if err then error(("%s: %s"):format(url, err), 0) end
    return res.body
end

--- Merge the pages of a continued action=query response into `pages_by_title`,
--- in place. List fields (links) are concatenated. Other fields keep the value
--- of the first response that has them.
---@param pages_by_title table<string, table>
---@param pages table[]
local function merge_pages(pages_by_title, pages)
    for _, page in ipairs(pages) do
        local merged = pages_by_title[page.title]
        if not merged then
            pages_by_title[page.title] = page
        else
            for key, value in pairs(page) do
                if merged[key] == nil then
                    merged[key] = value
                elseif vim.islist(value) and vim.islist(merged[key]) then
                    vim.list_extend(merged[key], value)
                end
            end
        end
    end
end

---@class wikipedia.QueryResult
---@field pages table<string, table> page objects by title
---@field normalized table<string, string> requested title → normalized title
---@field redirects table<string, string> redirect title → target title

--- Run an action=query request with `params` (formatversion 2) and follow its
--- continuation until complete. Raises on a failed request, invalid JSON or an
--- API error.
---@async
---@param params table<string, string|integer> query parameters without action, format
---@return wikipedia.QueryResult
local function api_query(params)
    ---@type wikipedia.QueryResult
    local result = { pages = {}, normalized = {}, redirects = {} }
    local continue = {}
    while continue do
        local base = { action = "query", format = "json", formatversion = 2 }
        local query = vim.tbl_extend("force", base, params, continue)
        local url = tostring(vim.uri.new({ scheme = "https", host = HOST, path = "/w/api.php", query = query }))
        local body = get(url, nil)
        local ok, response = pcall(vim.json.decode, body)
        if not ok then error(("%s: %s"):format(url, response), 0) end
        if type(response) ~= "table" or not response.query then
            local info = type(response) == "table" and response.error and response.error.info
            error(("%s: %s"):format(url, info or "response without query"), 0)
        end
        for _, field in ipairs({ "normalized", "redirects" }) do
            for _, alias in ipairs(response.query[field] or {}) do
                result[field][alias.from] = alias.to
            end
        end
        merge_pages(result.pages, response.query.pages or {})
        continue = response.continue
    end
    return result
end

--- The page that `title` names in an action=query `response`, after its
--- normalization and each redirect, or false when it has no article.
---@param response wikipedia.QueryResult
---@param title string
---@return wikipedia.Page|false
local function page_of(response, title)
    local normalized = response.normalized[title] or title
    local target, seen = normalized, {}
    while response.redirects[target] and not seen[target] do
        seen[target] = true
        target = response.redirects[target]
    end
    local page = response.pages[target]
    if not page or page.missing or page.invalid then return false end
    ---@type wikipedia.Page
    local result = {
        title = page.title,
        redirect = target ~= normalized,
        disambiguation = page.pageprops ~= nil and page.pageprops.disambiguation ~= nil,
        extract = page.extract or "",
    }
    return result
end

--- Look up `titles`: per title its page, or false when it has no article.
--- Cached titles send no request. The others are sent in requests of at most
--- 50 titles.
---@async
---@param titles string[]
---@return table<string, wikipedia.Page|false> results
function M.query(titles)
    local results, uncached, seen = {}, {}, {}
    for _, title in ipairs(titles) do
        if not seen[title] then
            seen[title] = true
            if not is_valid_title(title) then
                results[title] = false
            else
                local cached = read_cached(M.cache_path("query", title, "json"))
                if cached ~= nil then
                    results[title] = cached
                else
                    table.insert(uncached, title)
                end
            end
        end
    end

    for i_first = 1, #uncached, MAX_TITLES do
        local batch = vim.list_slice(uncached, i_first, i_first + MAX_TITLES - 1)
        local response = api_query({
            titles = table.concat(batch, "|"),
            redirects = 1,
            prop = "extracts|pageprops",
            ppprop = "disambiguation",
            exintro = 1,
            explaintext = 1,
            exlimit = "max",
        })
        for _, title in ipairs(batch) do
            results[title] = page_of(response, title)
            write(M.cache_path("query", title, "json"), vim.json.encode(results[title]))
        end
    end
    return results
end

--- The meanings that the plain text of disambiguation page `extract` lists
--- before its "See also" section: each line that is not empty, not a heading
--- and does not end with ':'. A line's title is the longest of `link_titles`
--- that starts it, followed by the end of the line or a character that is not
--- alphanumeric.
---@param extract string
---@param link_titles string[]
---@return wikipedia.Meaning[]
local function parse_meanings(extract, link_titles)
    local longest_first = vim.list_extend({}, link_titles)
    table.sort(longest_first, function(a, b) return #a > #b end)
    local meanings = {}
    for line in vim.gsplit(extract, "\n", { plain = true }) do
        line = vim.trim(line)
        if line:match("^==+%s*See also%s*==+$") then break end
        if line ~= "" and not line:match("^==.*==$") and not line:match(":$") then
            local title
            for _, link_title in ipairs(longest_first) do
                if vim.startswith(line, link_title) and not line:sub(#link_title + 1, #link_title + 1):match("[%w\128-\255]") then
                    title = link_title
                    break
                end
            end
            table.insert(meanings, { title = title, text = line })
        end
    end
    return meanings
end

--- The meanings listed by disambiguation page `title`, one per line. A page
--- without an article lists none.
---@async
---@param title string
---@return wikipedia.Meaning[]
function M.meanings(title)
    if not is_valid_title(title) then return {} end
    local path = M.cache_path("meanings", title, "json")
    local cached = read_cached(path)
    if cached then return cached end
    local response = api_query({
        titles = title,
        redirects = 1,
        prop = "extracts|links",
        explaintext = 1,
        plnamespace = 0,
        pllimit = "max",
    })
    local _, page = next(response.pages)
    local meanings = {}
    if page and page.extract then
        local link_titles = vim.tbl_map(function(link) return link.title end, page.links or {})
        meanings = parse_meanings(page.extract, link_titles)
    end
    write(path, vim.json.encode(meanings))
    return meanings
end

--- `title` as the percent-encoded path segment of an article URL.
---@param title string
---@return string
local function title_segment(title)
    return vim.uri.encode((title:gsub(" ", "_")), "rfc3986")
end

--- A cache file holding the HTML of article `title` (Wikipedia REST API
--- page/html).
---@async
---@param title string
---@return string path
function M.html(title)
    local path = M.cache_path("html", title, "html")
    if M.is_fresh(path) then return path end
    local url = REST_HTML .. title_segment(title):gsub("/", "%%2F")
    replace_file(path, function(tmp) get(url, tmp) end)
    return path
end

--- The URL of article `title`.
---@param title string
---@return string
function M.url(title)
    return "https://" .. HOST .. "/wiki/" .. title_segment(title)
end

--- The page title of an English Wikipedia URL, desktop or mobile host,
--- `/wiki/<title>` or `/w/index.php?title=<title>`. Nil for other URLs. A
--- title of another namespace (`File:…`, `Talk:…`) is returned as it is.
---@param url string
---@return string|nil title
function M.title_from_url(url)
    local uri = vim.uri.parse(url)
    if not uri or (uri.host ~= HOST and uri.host ~= MOBILE_HOST) then return nil end
    local title
    if vim.startswith(uri.path, "/wiki/") then
        title = vim.uri.decode(uri.path:sub(#"/wiki/" + 1))
    elseif uri.path == "/w/index.php" and uri.query then
        title = uri.query.title
    end
    if type(title) ~= "string" or title == "" then return nil end
    return (title:gsub("_", " "))
end

return M
