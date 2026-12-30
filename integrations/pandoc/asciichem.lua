-- asciichem.lua — a Pandoc Lua filter that renders fenced `asciichem`
-- code blocks through the `asciichem` CLI.
--
--   pandoc doc.md --lua-filter=integrations/pandoc/asciichem.lua -o doc.html
--
-- Default mode per target: `svg` for HTML-family writers, `latex`
-- (mhchem `\ce{...}`) for LaTeX-family writers. Override per block with
-- a fenced attribute:
--
--   ```{ .asciichem mode=structural-svg }
--   CH_3-CH_2-OH
--   ```
--
-- Modes: svg | structural-svg | mathml | html | latex | text.
-- The CLI is `asciichem` on PATH, overridable with ASCIICHEM_BIN.
-- A malformed block is left as source (with a warning on stderr).
--
-- This is a rendering adapter only: it never parses documents or
-- chemistry itself — Pandoc owns the document model and the CLI owns
-- the chemistry.

local CLI = os.getenv("ASCIICHEM_BIN") or "asciichem"

local MODES = {
  ["svg"] = true,
  ["structural-svg"] = true,
  ["mathml"] = true,
  ["html"] = true,
  ["latex"] = true,
  ["text"] = true,
}

local HTML_FORMATS = {
  html = true, html4 = true, html5 = true, revealjs = true,
  s5 = true, slidy = true, slideous = true, dzslides = true,
  epub = true, epub2 = true, epub3 = true,
}

local LATEX_FORMATS = { latex = true, beamer = true }

local cache = {}

local function render(source, format)
  local key = format .. "\0" .. source
  local cached = cache[key]
  if cached ~= nil then
    if cached == false then return nil end
    return cached
  end
  local ok, result = pcall(pandoc.pipe, CLI, { "convert", "-i", source, "-t", format }, "")
  if ok then
    cache[key] = result
    return result
  end
  cache[key] = false
  return nil
end

local function raw_target(mode)
  if mode == "latex" then return "latex" end
  return "html" -- svg, structural-svg, mathml, html all embed as HTML
end

function CodeBlock(block)
  if not block.classes:includes("asciichem") then return nil end
  local source = block.text
  if source == nil or source:match("^%s*$") then return nil end

  local requested = block.attributes["mode"]
  local mode
  if requested ~= nil then
    if not MODES[requested] then
      io.stderr:write("asciichem: unknown mode '" .. requested .. "'; leaving block as source\n")
      return nil
    end
    mode = requested
  elseif HTML_FORMATS[FORMAT] then
    mode = "svg"
  elseif LATEX_FORMATS[FORMAT] then
    mode = "latex"
  else
    -- No default rendering for this writer; leave the block as source.
    return nil
  end

  local rendered = render(source, mode)
  if rendered == nil then
    io.stderr:write("asciichem: convert failed; leaving the block as source\n")
    return nil
  end

  if mode == "text" then
    return pandoc.CodeBlock(rendered, pandoc.Attr("", { "asciichem-output" }))
  end
  return pandoc.RawBlock(raw_target(mode), rendered)
end
