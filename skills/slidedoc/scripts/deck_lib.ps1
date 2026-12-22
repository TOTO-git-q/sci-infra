# slidedoc deck_lib.ps1 - PowerPoint COM helpers (ASCII only; dot-source me)
# Palette defaults; override after dot-sourcing if the house style differs.
$SD_INK = 3353119; $SD_MUTED = 7891802; $SD_FAINT = 10918538
$SD_ACC1 = 6708237; $SD_ACC2 = 5202884           # teal / warm red
$SD_LINE = 14211288; $SD_CARD = 16119288; $SD_TINT = 15790051; $SD_WHITE = 16777215
$SD_GREEN = 7052602; $SD_GREENW = 13624255; $SD_RED = 5202884; $SD_REDW = 13160432
$SD_FONT = "Calibri"
$SD_DOT = [char]0x00B7; $SD_ND = [char]0x2013; $SD_MN = [char]0x2212

function SD-GetDeck($namePattern, $openPath) {
  try { $app = [Runtime.InteropServices.Marshal]::GetActiveObject("PowerPoint.Application") }
  catch { $app = New-Object -ComObject PowerPoint.Application }
  $app.Visible = -1
  $p = $null; foreach ($x in $app.Presentations) { if ($x.Name -like $namePattern) { $p = $x } }
  if ($p -eq $null -and $openPath) { $p = $app.Presentations.Open($openPath, 0, 0, 0) }
  return $p
}

function SD-Sentinel($p, $slideCount, $idx, $titleLike) {
  if ($slideCount -gt 0 -and $p.Slides.Count -ne $slideCount) { throw ("sentinel: slides=" + $p.Slides.Count) }
  if ($idx -gt 0) {
    $t = ""; foreach ($sh in $p.Slides.Item($idx).Shapes) { if ($sh.Name -eq "Title") { $t = $sh.TextFrame.TextRange.Text } }
    if ($t -notlike $titleLike) { throw ("sentinel: s" + $idx + " title=" + $t) }
  }
}

function SD-Shadow($p, $dir, $tag) {
  $f = ($dir + "\shadow_" + (Get-Date -Format "MMdd_HHmm") + "_" + $tag + ".pptx")
  $p.SaveCopyAs($f); return $f
}

function SD-Kill($s, $prefix) {
  foreach ($sh in @($s.Shapes)) { if ($sh.Name -like ($prefix + "*")) { $sh.Delete() } }
}

function SD-TB($s, $l, $tp, $w, $h, $txt, $sz, $bold, $rgb, $alg, $nm) {
  $b = $s.Shapes.AddTextbox(1, [single]$l, [single]$tp, [single]$w, [single]$h); $b.TextFrame.WordWrap = -1
  $b.TextFrame.MarginLeft = 0; $b.TextFrame.MarginRight = 0; $b.TextFrame.MarginTop = 0; $b.TextFrame.MarginBottom = 0
  $b.TextFrame.TextRange.Text = [string]$txt
  $b.TextFrame.TextRange.Font.Name = $SD_FONT; $b.TextFrame.TextRange.Font.NameFarEast = $SD_FONT
  $b.TextFrame.TextRange.Font.Size = [single]$sz; $b.TextFrame.TextRange.Font.Bold = [int]$bold
  $b.TextFrame.TextRange.Font.Color.RGB = [int]$rgb; $b.TextFrame.TextRange.ParagraphFormat.Alignment = [int]$alg
  $b.Name = $nm; return $b
}

function SD-Head($s, $kick, $title, $sub) {
  [void](SD-TB $s 40 27 878 23 $kick 12 -1 $SD_MUTED 1 "Kicker")
  [void](SD-TB $s 40 46 882 32 $title 22 -1 $SD_INK 1 "Title")
  if ($sub -ne "") { [void](SD-TB $s 40 78 882 22 $sub 13.5 0 $SD_MUTED 1 "Subtitle") }
  [void](SD-TB $s 896 508 43 12 ([string]$s.SlideIndex) 10 0 $SD_FAINT 3 "PageNum")
}

function SD-Note($s, $txt) { [void](SD-TB $s 40 498 848 14 $txt 9 0 $SD_FAINT 1 "Caption") }

function SD-OrientLines($s, $what, $read) {
  foreach ($pair in @(@("WHAT", $what, 104), @("READ", $read, 119))) {
    $b = SD-TB $s 40 $pair[2] 880 13 ($pair[0] + "   " + $pair[1]) 9.5 0 $SD_MUTED 1 ("RK_" + $pair[0].ToLower())
    $b.TextFrame.TextRange.Characters(1, $pair[0].Length).Font.Bold = -1
    $b.TextFrame.TextRange.Characters(1, $pair[0].Length).Font.Color.RGB = $SD_ACC1
  }
}

function SD-FigW($s, $file, $w, $l, $tp) {
  $a = $s.Shapes.AddPicture($file, 0, -1, [single]$l, [single]$tp, -1, -1)
  $a.LockAspectRatio = -1; $a.Width = [single]$w; $a.Left = [single]$l; $a.Top = [single]$tp
  $a.Name = "Figure"; return $a
}

# Three-block labeled takeaway band with hairline separators.
# blocks: array of @(label, boldClaim, detail1, detail2 [, labelColorRGB])
function SD-KwBand($s, $blocks, $top) {
  if (-not $top) { $top = 424 }
  SD-Kill $s "BK_"
  foreach ($sh in @($s.Shapes)) { if ($sh.Name -eq "Band" -or $sh.Name -eq "BandText") { $sh.Delete() } }
  $bx = $s.Shapes.AddShape(1, 40, [single]$top, 880, 70)
  $bx.Fill.Solid(); $bx.Fill.ForeColor.RGB = $SD_CARD; $bx.Line.Visible = 0; $bx.Shadow.Visible = 0; $bx.Name = "Band"
  foreach ($xx in @(334, 626)) {
    $sep = $s.Shapes.AddLine([single]$xx, [single]($top + 10), [single]$xx, [single]($top + 60))
    $sep.Line.ForeColor.RGB = $SD_LINE; $sep.Line.Weight = [single]0.75; $sep.Name = ("BK_sep" + $xx)
  }
  $i = 0
  foreach ($b in $blocks) {
    $L = 56 + $i * 292; $w = 262
    $lcol = $SD_MUTED; if ($b.Count -ge 5) { $lcol = $b[4] }
    [void](SD-TB $s $L ($top + 7) $w 12 $b[0] 9 -1 $lcol 1 ("BK_" + $i + "_0"))
    [void](SD-TB $s $L ($top + 20) $w 16 $b[1] 12.5 -1 $SD_INK 1 ("BK_" + $i + "_1"))
    [void](SD-TB $s $L ($top + 39) $w 13 $b[2] 9.5 0 $SD_INK 1 ("BK_" + $i + "_2"))
    [void](SD-TB $s $L ($top + 53) $w 13 $b[3] 9.5 0 $SD_MUTED 1 ("BK_" + $i + "_3"))
    $i += 1
  }
}

function SD-Chip($s, $l, $tp, $txt, $fontRGB, $borderRGB, $fillRGB, $nm) {
  $w = [Math]::Max(40, 12 + 5.4 * $txt.Length)
  $r = $s.Shapes.AddShape(5, [single]$l, [single]$tp, [single]$w, 19); $r.Adjustments.Item(1) = 0.5
  $r.Fill.Solid(); $r.Fill.ForeColor.RGB = [int]$fillRGB; $r.Shadow.Visible = 0; $r.Name = $nm
  if ($borderRGB -ge 0) { $r.Line.Visible = -1; $r.Line.ForeColor.RGB = [int]$borderRGB; $r.Line.Weight = [single]0.75 }
  else { $r.Line.Visible = 0 }
  $r.TextFrame.MarginLeft = 5; $r.TextFrame.MarginRight = 5; $r.TextFrame.MarginTop = 0; $r.TextFrame.MarginBottom = 0
  $r.TextFrame.TextRange.Text = $txt; $r.TextFrame.TextRange.Font.Name = $SD_FONT; $r.TextFrame.TextRange.Font.NameFarEast = $SD_FONT
  $r.TextFrame.TextRange.Font.Size = [single]8.5; $r.TextFrame.TextRange.Font.Color.RGB = [int]$fontRGB
  $r.TextFrame.TextRange.ParagraphFormat.Alignment = 2
  return $r
}

# Three-line table. rows: array of string arrays (row 0 = header).
# boldMask (optional): 2D array same shape, 1 = bold cell.
function SD-ThreeLineTable($s, $l, $tp, $w, $h, $rows, $widths, $fontSz, $nm, $boldMask) {
  $nR = $rows.Count; $nC = $rows[0].Count
  $tbl = $s.Shapes.AddTable($nR, $nC, [single]$l, [single]$tp, [single]$w, [single]$h); $tbl.Name = $nm
  if ($widths) { for ($c = 0; $c -lt $nC; $c++) { $tbl.Table.Columns.Item($c + 1).Width = [single]$widths[$c] } }
  for ($r = 0; $r -lt $nR; $r++) {
    for ($c = 0; $c -lt $nC; $c++) {
      $cell = $tbl.Table.Cell($r + 1, $c + 1); $tr = $cell.Shape.TextFrame.TextRange
      $tr.Text = [string]$rows[$r][$c]
      $tr.Font.Name = $SD_FONT; $tr.Font.NameFarEast = $SD_FONT; $tr.Font.Size = [single]$fontSz
      $isBold = 0; if ($r -eq 0) { $isBold = -1 } elseif ($boldMask) { if ($boldMask[$r][$c] -eq 1) { $isBold = -1 } }
      $tr.Font.Bold = [int]$isBold; $tr.Font.Color.RGB = $SD_INK
      $tr.ParagraphFormat.Alignment = [int]($(if ($c -eq 0) { 1 } else { 2 }))
      $cell.Shape.Fill.Visible = 0
      $cell.Shape.TextFrame.MarginLeft = 4; $cell.Shape.TextFrame.MarginRight = 4
      $cell.Shape.TextFrame.MarginTop = 1; $cell.Shape.TextFrame.MarginBottom = 1
      foreach ($bt in @(1, 2, 3, 4)) { $cell.Borders($bt).Visible = 0 }
    }
  }
  for ($c = 1; $c -le $nC; $c++) {
    $b1 = $tbl.Table.Cell(1, $c).Borders(1); $b1.Visible = -1; $b1.ForeColor.RGB = $SD_INK; $b1.Weight = [single]2
    $b2 = $tbl.Table.Cell(1, $c).Borders(3); $b2.Visible = -1; $b2.ForeColor.RGB = $SD_INK; $b2.Weight = [single]1
    $b3 = $tbl.Table.Cell($nR, $c).Borders(3); $b3.Visible = -1; $b3.ForeColor.RGB = $SD_INK; $b3.Weight = [single]2
  }
  return $tbl
}

# Direction-pip grid. states: hashtable "RowLabel" -> array of state strings
# (GREEN/GREENW/RED/REDW/WHITE); colLabels: array shown under the grid.
function SD-PipGrid($s, $l, $tp, $states, $rowLabels, $colLabels, $nm) {
  $pw = 17; $pitch = 23; $ri = 0
  foreach ($rl in $rowLabels) {
    $ly = $tp + $ri * 27
    [void](SD-TB $s ($l - 26) ($ly + 2) 22 12 $rl 9 0 $SD_FAINT 1 ($nm + "_rl" + $ri))
    $row = $states[$rl]
    for ($c = 0; $c -lt $row.Count; $c++) {
      $pip = $s.Shapes.AddShape(1, [single]($l + $c * $pitch), [single]$ly, [single]$pw, [single]$pw)
      $pip.Shadow.Visible = 0; $pip.Name = ($nm + "_p" + $ri + "_" + $c)
      switch ($row[$c]) {
        "GREEN"  { $pip.Fill.Solid(); $pip.Fill.ForeColor.RGB = $SD_GREEN;  $pip.Line.Visible = 0 }
        "GREENW" { $pip.Fill.Solid(); $pip.Fill.ForeColor.RGB = $SD_GREENW; $pip.Line.Visible = 0 }
        "RED"    { $pip.Fill.Solid(); $pip.Fill.ForeColor.RGB = $SD_RED;    $pip.Line.Visible = 0 }
        "REDW"   { $pip.Fill.Solid(); $pip.Fill.ForeColor.RGB = $SD_REDW;   $pip.Line.Visible = 0 }
        default  { $pip.Fill.Solid(); $pip.Fill.ForeColor.RGB = $SD_WHITE;  $pip.Line.Visible = -1; $pip.Line.ForeColor.RGB = $SD_LINE; $pip.Line.Weight = [single]0.75 }
      }
    }
    $ri += 1
  }
  for ($c = 0; $c -lt $colLabels.Count; $c++) {
    [void](SD-TB $s ($l + $c * $pitch - 3) ($tp + $rowLabels.Count * 27 + 2) ($pw + 8) 10 $colLabels[$c] 7.5 0 $SD_FAINT 2 ($nm + "_cl" + $c))
  }
}

# Hypothesis / prediction box: big id + scope chip + bold claim + direction glyph + pointer.
function SD-HypBox($s, $l, $tp, $w, $h, $accent, $tint, $id, $scope, $claim, $glyph, $pointer, $nm) {
  $bx = $s.Shapes.AddShape(5, [single]$l, [single]$tp, [single]$w, [single]$h); $bx.Adjustments.Item(1) = 0.06
  $bx.Fill.Solid(); $bx.Fill.ForeColor.RGB = $SD_WHITE
  $bx.Line.Visible = -1; $bx.Line.ForeColor.RGB = [int]$accent; $bx.Line.Weight = [single]1.75; $bx.Shadow.Visible = 0; $bx.Name = $nm
  [void](SD-TB $s ($l + 20) ($tp + 12) 60 28 $id 21 -1 $accent 1 ($nm + "_id"))
  $ch = SD-Chip $s ($l + 76) ($tp + 16) $scope $accent -1 $tint ($nm + "_chip")
  $ch.TextFrame.TextRange.Font.Bold = -1
  [void](SD-TB $s ($l + 20) ($tp + 48) ($w - 110) 40 $claim 13.5 -1 $SD_INK 1 ($nm + "_t"))
  [void](SD-TB $s ($l + $w - 54) ($tp + 40) 40 36 $glyph 24 0 $accent 2 ($nm + "_g"))
  [void](SD-TB $s ($l + 20) ($tp + $h - 24) ($w - 40) 14 $pointer 9.5 0 $SD_FAINT 1 ($nm + "_p"))
}

function SD-Renumber($p) {
  foreach ($sl in $p.Slides) { foreach ($sh in $sl.Shapes) { if ($sh.Name -eq "PageNum") { $sh.TextFrame.TextRange.Text = [string]$sl.SlideIndex } } }
}

function SD-Export($p, $idx, $path) { $p.Slides.Item($idx).Export($path, "PNG", 1600, 900) }
