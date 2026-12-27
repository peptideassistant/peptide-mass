" Atom counts (C, H, N, O, S) of each residue: the amino acid minus one water.
let s:residues = {
      \ 'G': [2, 3, 1, 1, 0],   'A': [3, 5, 1, 1, 0],  'S': [3, 5, 1, 2, 0],
      \ 'P': [5, 7, 1, 1, 0],   'V': [5, 9, 1, 1, 0],  'T': [4, 7, 1, 2, 0],
      \ 'C': [3, 5, 1, 1, 1],   'L': [6, 11, 1, 1, 0], 'I': [6, 11, 1, 1, 0],
      \ 'N': [4, 6, 2, 2, 0],   'D': [4, 5, 1, 3, 0],  'Q': [5, 8, 2, 2, 0],
      \ 'K': [6, 12, 2, 1, 0],  'E': [5, 7, 1, 3, 0],  'M': [5, 9, 1, 1, 1],
      \ 'H': [6, 7, 3, 1, 0],   'F': [9, 9, 1, 1, 0],  'R': [6, 12, 4, 1, 0],
      \ 'Y': [9, 9, 1, 2, 0],   'W': [11, 10, 2, 1, 0],
      \ }
let s:average = [12.011, 1.008, 14.007, 15.999, 32.06]
let s:monoisotopic = [12.0, 1.00782503223, 14.00307400443, 15.99491461957, 31.9720711744]
let s:proton = 1.007276466621

" Returns {'sequence', 'formula', 'average', 'monoisotopic'} for one-letter
" codes. Case and white space are ignored. Options: acetyl, amide, disulfides.
function! peptide_mass#Calculate(sequence, ...) abort
  let l:options = extend({'acetyl': 0, 'amide': 0, 'disulfides': 0}, a:0 ? a:1 : {})
  let l:sequence = toupper(substitute(a:sequence, '\_s\+', '', 'g'))
  if l:sequence ==# ''
    throw 'peptide_mass: sequence is empty'
  endif

  " Water, then the changes to each end, then two H lost per disulfide bond.
  let l:atoms = [0, 2 - 2 * l:options.disulfides, 0, 1, 0]
  if l:options.acetyl
    call s:Add(l:atoms, [2, 2, 0, 1, 0])
  endif
  if l:options.amide
    call s:Add(l:atoms, [0, 1, 1, -1, 0])
  endif
  let l:cysteines = 0
  for l:residue in split(l:sequence, '\zs')
    if !has_key(s:residues, l:residue)
      throw 'peptide_mass: unknown amino acid: ' . l:residue
    endif
    let l:cysteines += l:residue ==# 'C'
    call s:Add(l:atoms, s:residues[l:residue])
  endfor
  if l:options.disulfides < 0 || l:options.disulfides * 2 > l:cysteines
    throw 'peptide_mass: disulfides needs two cysteines per bond'
  endif

  let l:formula = ''
  for l:i in range(5)
    if l:atoms[l:i] > 0
      let l:formula .= 'CHNOS'[l:i] . (l:atoms[l:i] > 1 ? l:atoms[l:i] : '')
    endif
  endfor
  return {
        \ 'sequence': l:sequence,
        \ 'formula': l:formula,
        \ 'average': s:Weigh(l:atoms, s:average),
        \ 'monoisotopic': s:Weigh(l:atoms, s:monoisotopic),
        \ }
endfunction

" :PeptideMass [-acetyl] [-amide] [-disulfides=N] [sequence]
function! peptide_mass#Command(args) abort
  let l:options = {}
  let l:sequence = ''
  try
    for l:arg in a:args
      if l:arg =~# '^-\(acetyl\|amide\)$'
        let l:options[l:arg[1:]] = 1
      elseif l:arg =~# '^-disulfides=\d\+$'
        let l:options.disulfides = str2nr(matchstr(l:arg, '\d\+$'))
      elseif l:arg =~# '^-'
        throw 'peptide_mass: unknown option: ' . l:arg
      else
        let l:sequence .= l:arg
      endif
    endfor
    let l:p = peptide_mass#Calculate(l:sequence ==# '' ? expand('<cword>') : l:sequence, l:options)
  catch /^peptide_mass: /
    echohl ErrorMsg | echomsg v:exception | echohl None
    return
  endtry
  echomsg printf('%s  %s  average %.3f g/mol  monoisotopic %.5f Da  [M+H]+ %.4f  [M+2H]2+ %.4f',
        \ l:p.sequence, l:p.formula, l:p.average, l:p.monoisotopic,
        \ l:p.monoisotopic + s:proton, l:p.monoisotopic / 2 + s:proton)
endfunction

function! peptide_mass#Complete(lead, line, position) abort
  return filter(['-acetyl', '-amide', '-disulfides=1'], 'stridx(v:val, a:lead) == 0')
endfunction

function! s:Add(atoms, part) abort
  call map(a:atoms, 'v:val + a:part[v:key]')
endfunction

function! s:Weigh(atoms, masses) abort
  let l:sum = 0.0
  for l:i in range(5)
    let l:sum += a:atoms[l:i] * a:masses[l:i]
  endfor
  return l:sum
endfunction
