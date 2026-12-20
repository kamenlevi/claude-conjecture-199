-- pandoc Lua filter for the PDF of REPORT_REVISED.md: layout only, no change of wording.
-- * inline code gets break points after / _ . - = : , | and is escaped, so long paths do not run into the margin
-- * links whose text is short (doi:..., ORCID) are set in an \mbox so that a DOI is never split across lines
-- * bare URLs become \url{} (xurl allows breaks)
local map = { ["\\"] = "\\textbackslash{}", ["{"] = "\\{", ["}"] = "\\}", ["$"] = "\\$", ["&"] = "\\&", ["#"] = "\\#",
  ["^"] = "\\textasciicircum{}", ["_"] = "\\_", ["%"] = "\\%", ["~"] = "\\textasciitilde{}" }
local brk = { ["/"] = true, ["_"] = true, ["."] = true, ["-"] = true, ["="] = true, [":"] = true, [","] = true, ["|"] = true }

local function esc(s, allow_breaks)
  local out = {}
  for ch in s:gmatch(utf8.charpattern) do
    out[#out + 1] = map[ch] or ch
    if allow_breaks and brk[ch] then out[#out + 1] = "\\allowbreak{}" end
  end
  return table.concat(out)
end

function Code(el)
  return pandoc.RawInline("latex", "\\texttt{" .. esc(el.text, true) .. "}")
end

function Link(el)
  local text = pandoc.utils.stringify(el.content)
  if el.target:match("^https?://") and #text <= 60 then
    return pandoc.RawInline("latex", "\\href{" .. el.target .. "}{\\mbox{" .. esc(text, false) .. "}}")
  end
end

function Str(el)
  local pre, url, post = el.text:match("^(.-)(https?://[%w%-%._~:/%?#%[%]@!%$&'%*%+,;=%%]+)(.*)$")
  if url then
    local trail = url:match("[%.,;:%)]+$") or ""
    url = url:sub(1, #url - #trail)
    return { pandoc.Str(pre), pandoc.RawInline("latex", "\\url{" .. url .. "}"), pandoc.Str(trail .. post) }
  end
end

-- tables with many columns are set in a smaller type size so that every column can hold its longest word
function Table(el)
  if #el.colspecs >= 8 then
    return { pandoc.RawBlock("latex", "\\begingroup\\renewcommand{\\tablesize}{\\scriptsize}"), el, pandoc.RawBlock("latex", "\\endgroup") }
  end
end
