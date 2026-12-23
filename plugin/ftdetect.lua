vim.filetype.add {
    extension = {
        osascript = "applescript",
        aql = "aql",
        usage = "complgen",
        crd = "asciidoc.chordpro",
        cypher = "cypher", cyp = "cypher", cql = "cypher",
        mlr = "miller",
        wesl = "wesl",
        -- Chemical line notation. A `.smarts` file is not written in SMILES, so
        -- the dialect is recorded in the filetype; both share one parser.
        -- `.smi` otherwise resolves to the built-in `mib`.
        smi = "smiles", smiles = "smiles", cxsmiles = "smiles", rsmi = "smiles",
        smarts = "smarts", sma = "smarts", smirks = "smarts",
        pdb = "pdb",
        piano = "piano",
        pml = "pymol",
        cif = "star",
        info = "text",
        tsv = "tsv", tab = "tsv", bed = "tsv",
        ipynb = "python",
        gitconfig = "gitconfig",
        ndjson = "jsonl", -- jsonl is native. ndjson is the same format.
        cyjs = "json", -- cytoscape
        mrv = "xml", -- Marvin Document. ChemAxon Markup Language.
    },
    filename = {
        ["karabiner.json"] = "json.karabiner",
    },
    pattern = {
        [".*%.blend%.py"] = "python.blender",
        [".*sioyek.*/prefs[%w_]*%.config"] = "sioyek",
        [".*sioyek.*/keys[%w_]*%.config"] = "sioyek",
        [".*%.py"] = {
            function(_, bufnr)
                local first = vim.api.nvim_buf_get_lines(bufnr, 0, 1, false)[1] or ""
                if first:match("blender") then
                    return "python.blender"
                end
            end,
            { priority = 10 },
        },
    },
}
