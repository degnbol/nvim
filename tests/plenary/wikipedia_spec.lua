---@diagnostic disable: undefined-global
-- Tests for lua/wikipedia, with vim.net.request stubbed: no network.

local wikipedia = require("wikipedia")

local async = vim.async
local real_request = vim.net.request
local real_cache_home = vim.env.XDG_CACHE_HOME

---@class StubRequest
---@field url string
---@field opts table
---@field cb fun(err: string|nil, res: table|nil)
---@field closed boolean

---@type StubRequest[]
local requests

--- Answer `req` with HTTP 200 and `body`, a JSON-encoded table when not a
--- string. Like curl, writes the body to opts.outpath when given.
local function respond(req, body)
    if type(body) ~= "string" then body = vim.json.encode(body) end
    if req.opts.outpath then
        assert.are.equal(0, vim.fn.writefile(vim.split(body, "\n"), req.opts.outpath, "b"))
        body = ""
    end
    req.cb(nil, { body = body, status = 200, headers = {} })
end

--- Answer `req` with the error of a failed request.
local function fail(req, err)
    req.cb(err, { body = "", status = 503, headers = {} })
end

--- The decoded query parameters of a request URL.
local function params(req)
    return vim.uri.parse(req.url).query
end

--- Run async `fn` in a task and answer each request it sends with the next of
--- `responses`. A response that is a function answers its request itself.
--- Returns the results of `fn`, or raises its error.
local function call(fn, responses)
    local n_before = #requests
    local i_answered = n_before
    local task = async.run(fn)
    while not task:completed() do
        if i_answered < #requests then
            i_answered = i_answered + 1
            local response = responses[i_answered - n_before]
            if type(response) == "function" then
                response(requests[i_answered])
            else
                respond(requests[i_answered], response)
            end
        else
            assert(vim.wait(1000, function() return task:completed() or i_answered < #requests end),
                "no request to answer and no result")
        end
    end
    return task:wait()
end

--- Point the cache at an empty directory and replace vim.net.request with a
--- stub that records each request in `requests`.
-- A function, not top-level code: plenary runs before_each only inside a describe.
local function stub()
    vim.env.XDG_CACHE_HOME = vim.fn.tempname()
    requests = {}
    vim.net.request = function(url, opts, cb)
        local req = { url = url, opts = opts, cb = cb, closed = false }
        table.insert(requests, req)
        return {
            close = function(_, on_close)
                req.closed = true
                vim.schedule(function()
                    cb("Request closed", nil)
                    if on_close then on_close() end
                end)
            end,
        }
    end
end

--- Undo `stub`: restore vim.net.request and the cache, and delete the stub cache.
local function unstub()
    vim.net.request = real_request
    vim.fn.delete(vim.env.XDG_CACHE_HOME, "rf")
    vim.env.XDG_CACHE_HOME = real_cache_home
end

-- The shape of a recorded action=query response (formatversion=2).
local QUERY_RESPONSE = {
    batchcomplete = true,
    query = {
        normalized = { { fromencoded = false, from = "zero-point_energy", to = "Zero-point energy" } },
        redirects = { { from = "Cellulases", to = "Cellulase" } },
        pages = {
            { title = "Nonexistentpagexyzq", missing = true },
            { title = "TS", pageid = 1, pageprops = { disambiguation = "" }, extract = "TS or Ts may refer to:\n\n" },
            { title = "Zero-point energy", pageid = 2, extract = "Zero-point energy (ZPE) is the lowest energy." },
            { title = "Cellulase", pageid = 3, extract = "Cellulase is an enzyme." },
        },
    },
}

describe("wikipedia.query", function()
    before_each(stub)
    after_each(unstub)

    it("resolves normalized, redirected, disambiguation and missing titles", function()
        local results = call(function()
            return wikipedia.query({ "Cellulases", "TS", "zero-point_energy", "Nonexistentpagexyzq" })
        end, { QUERY_RESPONSE })
        assert.are.same({
            Cellulases = { title = "Cellulase", redirect = true, disambiguation = false, extract = "Cellulase is an enzyme." },
            TS = { title = "TS", redirect = false, disambiguation = true, extract = "TS or Ts may refer to:\n\n" },
            ["zero-point_energy"] = {
                title = "Zero-point energy",
                redirect = false,
                disambiguation = false,
                extract = "Zero-point energy (ZPE) is the lowest energy.",
            },
            Nonexistentpagexyzq = false,
        }, results)
        assert.are.equal(1, #requests)
        assert.are.equal("Cellulases|TS|zero-point_energy|Nonexistentpagexyzq", params(requests[1]).titles)
        assert.are.equal("en.wikipedia.org", vim.uri.parse(requests[1].url).host)
        assert.is_string(requests[1].opts.headers["User-Agent"])
    end)

    it("sends a repeated title once", function()
        call(function() return wikipedia.query({ "TS", "TS" }) end, { QUERY_RESPONSE })
        assert.are.equal("TS", params(requests[1]).titles)
    end)

    it("follows a chain of redirects", function()
        local response = {
            query = {
                redirects = { { from = "A", to = "B" }, { from = "B", to = "C" } },
                pages = { { title = "C", pageid = 1, extract = "C is a letter." } },
            },
        }
        local results = call(function() return wikipedia.query({ "A" }) end, { response })
        assert.are.same({ title = "C", redirect = true, disambiguation = false, extract = "C is a letter." }, results.A)
    end)

    it("gives the section that a redirect names, else the article intro", function()
        local intros = {
            query = {
                redirects = {
                    { from = "Burst kinetics", to = "Enzyme kinetics", tofragment = "Pre-steady-state kinetics" },
                    { from = "Ping-pong mechanism", to = "Enzyme kinetics", tofragment = "Ping–pong mechanisms" },
                },
                pages = { { title = "Enzyme kinetics", pageid = 1, extract = "Enzyme kinetics is a study." } },
            },
        }
        local article = {
            query = {
                pages = {
                    {
                        title = "Enzyme kinetics",
                        pageid = 1,
                        extract = table.concat({
                            "Enzyme kinetics is a study.",
                            "",
                            "== Multi-substrate reactions ==",
                            'Substituted-enzyme ("ping–pong") mechanisms',
                            "",
                            "== Pre-steady-state kinetics ==",
                            "",
                            "In the first moment, no product has formed.",
                            "The burst phase follows.",
                            "",
                            "=== Burst phase ===",
                            "A subsection.",
                        }, "\n"),
                    },
                },
            },
        }
        local results = call(function()
            return wikipedia.query({ "Burst kinetics", "Ping-pong mechanism" })
        end, { intros, article })
        assert.are.same({
            title = "Enzyme kinetics",
            redirect = true,
            disambiguation = false,
            section = "Pre-steady-state kinetics",
            extract = "In the first moment, no product has formed.\nThe burst phase follows.",
        }, results["Burst kinetics"])
        assert.are.same({
            title = "Enzyme kinetics",
            redirect = true,
            disambiguation = false,
            extract = "Enzyme kinetics is a study.",
        }, results["Ping-pong mechanism"])
        assert.are.equal("Enzyme kinetics", params(requests[2]).titles)
        assert.is_nil(params(requests[2]).exintro)
    end)

    it("sends more than 50 titles in requests of at most 50", function()
        local titles = {}
        for i = 1, 51 do titles[i] = "T" .. i end
        local empty = { query = { pages = {} } }
        call(function() return wikipedia.query(titles) end, { empty, empty })
        assert.are.equal(2, #requests)
        assert.are.equal(50, #vim.split(params(requests[1]).titles, "|", { plain = true }))
        assert.are.equal("T51", params(requests[2]).titles)
    end)

    it("follows continuation and merges the extracts", function()
        local first = {
            continue = { excontinue = 1, continue = "||pageprops" },
            query = { pages = { { title = "Cat", pageid = 1, extract = "A cat." }, { title = "Dog", pageid = 2 } } },
        }
        local second = {
            query = { pages = { { title = "Cat", pageid = 1 }, { title = "Dog", pageid = 2, extract = "A dog." } } },
        }
        local results = call(function() return wikipedia.query({ "Cat", "Dog" }) end, { first, second })
        assert.are.equal("A cat.", results.Cat.extract)
        assert.are.equal("A dog.", results.Dog.extract)
        assert.are.equal("1", params(requests[2]).excontinue)
        assert.are.equal("||pageprops", params(requests[2]).continue)
    end)

    it("gives a title with '|' no article without a request", function()
        local results = call(function() return wikipedia.query({ "a|b" }) end, {})
        assert.are.same({ ["a|b"] = false }, results)
        assert.are.equal(0, #requests)
    end)

    it("answers cached titles, also 'no article', without a request", function()
        call(function() return wikipedia.query({ "Cellulases", "Nonexistentpagexyzq" }) end, { QUERY_RESPONSE })
        local results = call(function() return wikipedia.query({ "Cellulases", "Nonexistentpagexyzq" }) end, {})
        assert.are.equal("Cellulase", results.Cellulases.title)
        assert.is_false(results.Nonexistentpagexyzq)
        assert.are.equal(1, #requests)
    end)

    it("requests only the uncached titles", function()
        call(function() return wikipedia.query({ "Cellulases" }) end, { QUERY_RESPONSE })
        call(function() return wikipedia.query({ "Cellulases", "TS" }) end, { QUERY_RESPONSE })
        assert.are.equal("TS", params(requests[2]).titles)
    end)

    it("requests again after 30 days", function()
        call(function() return wikipedia.query({ "Nonexistentpagexyzq" }) end, { QUERY_RESPONSE })
        local cache_dir = vim.fs.joinpath(vim.fn.stdpath("cache"), "wikipedia")
        local files = vim.fs.find(function() return true end, { path = cache_dir, type = "file", limit = math.huge })
        assert.are.equal(1, #files)
        local old = os.time() - 31 * 24 * 3600
        assert(vim.uv.fs_utime(files[1], old, old))
        call(function() return wikipedia.query({ "Nonexistentpagexyzq" }) end, { QUERY_RESPONSE })
        assert.are.equal(2, #requests)
    end)

    it("closes a stalled request when the caller's timeout ends the task", function()
        local ok, err = async.run(function()
            return async.timeout(20, async.run(wikipedia.query, { "Cat" }))
        end):pwait(1000)
        assert.is_false(ok)
        assert.matches("timeout", err)
        assert.is_true(requests[1].closed)
    end)

    it("raises the error of a failed request, and caches nothing", function()
        local ok, err = pcall(call, function() return wikipedia.query({ "Cat" }) end, {
            function(req) fail(req, "Request failed with status 503") end,
        })
        assert.is_false(ok)
        assert.matches("status 503", err)
        call(function() return wikipedia.query({ "Cat" }) end, { QUERY_RESPONSE })
        assert.are.equal(2, #requests)
    end)

    it("raises the message of an API error", function()
        local ok, err = pcall(call, function() return wikipedia.query({ "Cat" }) end, {
            { error = { code = "maxlag", info = "Waiting for a database server" } },
        })
        assert.is_false(ok)
        assert.matches("Waiting for a database server", err)
    end)
end)

describe("wikipedia.meanings", function()
    before_each(stub)
    after_each(unstub)

    local DISAMBIGUATION = {
        query = {
            pages = {
                {
                    title = "TS",
                    pageid = 1,
                    extract = table.concat({
                        "TS or Ts may refer to:",
                        "",
                        "",
                        "== Chemistry ==",
                        "Tennessine, symbol Ts, a chemical element",
                        "Tosyl, a group in organic chemistry",
                        "",
                        "=== Linguistics ===",
                        "Ts (digraph), a digraph in the Latin alphabet",
                        "Turbine Steamship (ship prefix)",
                        "",
                        "== See also ==",
                        "All pages with titles beginning with TS",
                    }, "\n"),
                    links = {
                        { ns = 0, title = "Tennessine" },
                        { ns = 0, title = "Ts" },
                        { ns = 0, title = "Ts (digraph)" },
                        { ns = 0, title = "Tosylate" },
                    },
                },
            },
        },
    }

    it("lists one meaning per line before 'See also', titled by the longest link that starts it", function()
        local meanings = call(function() return wikipedia.meanings("TS") end, { DISAMBIGUATION })
        assert.are.same({
            { title = "Tennessine", text = "Tennessine, symbol Ts, a chemical element" },
            { title = nil, text = "Tosyl, a group in organic chemistry" },
            { title = "Ts (digraph)", text = "Ts (digraph), a digraph in the Latin alphabet" },
            { title = nil, text = "Turbine Steamship (ship prefix)" },
        }, meanings)
    end)

    it("merges the links of continued responses", function()
        local first = vim.deepcopy(DISAMBIGUATION)
        first.continue = { plcontinue = "1|0|Ts", continue = "||" }
        first.query.pages[1].links = { { ns = 0, title = "Tennessine" } }
        local second = { query = { pages = { { title = "TS", pageid = 1, links = { { ns = 0, title = "Ts (digraph)" } } } } } }
        local meanings = call(function() return wikipedia.meanings("TS") end, { first, second })
        assert.are.equal("Tennessine", meanings[1].title)
        assert.are.equal("Ts (digraph)", meanings[3].title)
    end)

    it("lists none for a title without an article", function()
        local missing = { query = { pages = { { title = "Nonexistentpagexyzq", missing = true } } } }
        assert.are.same({}, call(function() return wikipedia.meanings("Nonexistentpagexyzq") end, { missing }))
        assert.are.same({}, call(function() return wikipedia.meanings("a|b") end, {}))
        assert.are.equal(1, #requests)
    end)

    it("answers from the cache", function()
        call(function() return wikipedia.meanings("TS") end, { DISAMBIGUATION })
        local meanings = call(function() return wikipedia.meanings("TS") end, {})
        assert.are.equal(4, #meanings)
        assert.are.equal(1, #requests)
    end)
end)

describe("wikipedia.html", function()
    before_each(stub)
    after_each(unstub)

    it("writes the article HTML to a cache file", function()
        local path = call(function() return wikipedia.html("AC/DC") end, { "<p>Rock</p>\n" })
        assert.are.equal("<p>Rock</p>\n", vim.fn.readblob(path))
        assert.are.equal("https://en.wikipedia.org/api/rest_v1/page/html/AC%2FDC", requests[1].url)
        local again = call(function() return wikipedia.html("AC/DC") end, {})
        assert.are.equal(path, again)
        assert.are.equal(1, #requests)
    end)

    it("raises the error of a failed request", function()
        local ok, err = pcall(call, function() return wikipedia.html("Nonexistentpagexyzq") end, {
            function(req) fail(req, "Request failed with status 404") end,
        })
        assert.is_false(ok)
        assert.matches("status 404", err)
    end)

    it("leaves no file when the caller's timeout closes the request", function()
        local ok = async.run(function()
            return async.timeout(20, async.run(wikipedia.html, "Cat"))
        end):pwait(1000)
        assert.is_false(ok)
        assert.is_true(requests[1].closed)
        local cache_dir = vim.fs.joinpath(vim.fn.stdpath("cache"), "wikipedia")
        assert.are.same({}, vim.fs.find(function() return true end, { path = cache_dir, type = "file", limit = math.huge }))
    end)
end)

describe("wikipedia.url", function()
    it("builds the article URL", function()
        assert.are.equal("https://en.wikipedia.org/wiki/Zero-point_energy", wikipedia.url("Zero-point energy"))
        assert.are.equal(
            "https://en.wikipedia.org/wiki/Enzyme_kinetics#Pre-steady-state_kinetics",
            wikipedia.url("Enzyme kinetics", "Pre-steady-state kinetics")
        )
    end)

    it("round-trips through title_from_url", function()
        for _, title in ipairs({ "Who? a/b#c&d+e%f", "Schrödinger equation" }) do
            assert.are.equal(title, wikipedia.title_from_url(wikipedia.url(title)))
        end
    end)
end)

describe("wikipedia.title_from_url", function()
    local cases = {
        { "https://en.wikipedia.org/wiki/Zero-point_energy", "Zero-point energy" },
        { "https://en.wikipedia.org/wiki/Schr%C3%B6dinger_equation", "Schrödinger equation" },
        { "https://en.wikipedia.org/wiki/Zero-point_energy#History", "Zero-point energy" },
        { "https://en.m.wikipedia.org/wiki/Cellulase", "Cellulase" },
        { "http://en.wikipedia.org/wiki/AC/DC", "AC/DC" },
        { "https://en.wikipedia.org/w/index.php?title=Zero-point_energy&oldid=1", "Zero-point energy" },
        { "https://en.wikipedia.org/wiki/Who%3f", "Who?" },
        { "https://de.wikipedia.org/wiki/Nullpunktsenergie", nil },
        { "https://en.wikipedia.org/wiki/", nil },
        { "https://en.wikipedia.org/w/index.php?search=cat", nil },
        { "https://example.org/wiki/Cat", nil },
        { "not a url", nil },
    }
    for _, case in ipairs(cases) do
        it(case[1], function()
            assert.are.equal(case[2], wikipedia.title_from_url(case[1]))
        end)
    end
end)
