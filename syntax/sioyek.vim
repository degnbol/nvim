" sioyek config files: `name value` lines and `#` comments.
if exists("b:current_syntax")
    finish
endif

syn match sioyekComment '^#.*' contains=@Spell
syn match sioyekName '^\s*\zs[0-9A-Za-z_;]\+'
syn match sioyekDirective '^\s*\zs\%(source\|new_command\|new_macro\|new_js_command\|new_async_js_command\|keymap\)\>'
syn match sioyekUserCommand '\<_\w*'
syn match sioyekNumber '\s\zs-\?\d\+\%(\.\d*\)\?\>'
syn match sioyekKey '<[^> \t]\+>'
syn match sioyekDelimiter ';'
syn region sioyekString start='"' end='"' oneline

hi def link sioyekComment Comment
hi def link sioyekName Identifier
hi def link sioyekDirective Keyword
hi def link sioyekUserCommand Function
hi def link sioyekNumber Number
hi def link sioyekKey Special
hi def link sioyekDelimiter Delimiter
hi def link sioyekString String

let b:current_syntax = "sioyek"
