; Replaces the default file to filter the latex_block pattern: the
; grammar pairs any two `$` runs, so prose with shell variables or amounts
; parses as math. The latex_block node itself stays, so inline markdown
; between the dollars is still not parsed. The html_tag pattern is unchanged.

((html_tag) @injection.content
  (#set! injection.language "html")
  (#set! injection.combined))

((latex_block) @injection.content
  (#dollar-math? @injection.content)
  (#set! injection.language "latex")
  (#set! injection.include-children))
