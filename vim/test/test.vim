" vim -Nu NONE -es -S test/test.vim
execute 'set runtimepath^=' . fnameescape(expand('<sfile>:p:h:h'))
runtime plugin/peptide_mass.vim
let v:errors = []

" Formula, molecular weight and monoisotopic mass as listed by PubChem, with the compound ID.
let s:pubchem = [
      \ [439201, 'RPPGFSPFR', {}, 'C50H73N15O11', 1060.2, 1059.56139820],
      \ [172198, 'DRVYIHPF', {}, 'C50H71N13O12', 1046.2, 1045.53451475],
      \ [443363, 'YGGFM', {}, 'C27H35N5O7S', 573.7, 573.22571964],
      \ [9941957, 'GEPPPGKPADDAGLV', {}, 'C62H98N16O22', 1419.5, 1418.7041588],
      \ [9811102, 'MEHFPGP', {}, 'C37H51N9O10S', 813.9, 813.34796003],
      \ [36511, 'RPKPQQFFGLM', {'amide': 1}, 'C63H98N18O13S', 1347.6, 1346.72814642],
      \ [16133648, 'GIGAVLKVLTTGLPALISWIKRKRQQ', {'amide': 1}, 'C131H229N39O31', 2846.5, 2844.7541717],
      \ [439302, 'CYIQNCPLG', {'amide': 1, 'disulfides': 1}, 'C43H66N12O12S2', 1007.2, 1006.43645793],
      \ [644077, 'CYFQNCPRG', {'amide': 1, 'disulfides': 1}, 'C46H65N15O12S2', 1084.2, 1083.43785491],
      \ [16130571, 'SDAAVDTSSEITTKDLKEKKEVVEEAEN', {'acetyl': 1}, 'C129H215N33O55', 3108.3, 3106.5041280],
      \ ]
for [s:cid, s:sequence, s:options, s:formula, s:average, s:monoisotopic] in s:pubchem
  let s:p = peptide_mass#Calculate(s:sequence, s:options)
  call assert_equal(s:formula, s:p.formula, 'CID ' . s:cid)
  call assert_inrange(s:average - 0.06, s:average + 0.06, s:p.average, 'CID ' . s:cid)
  call assert_inrange(s:monoisotopic - 0.0005, s:monoisotopic + 0.0005, s:p.monoisotopic, 'CID ' . s:cid)
endfor

let s:free = {
      \ 'G': 'C2H5NO2', 'A': 'C3H7NO2', 'S': 'C3H7NO3', 'P': 'C5H9NO2', 'V': 'C5H11NO2',
      \ 'T': 'C4H9NO3', 'C': 'C3H7NO2S', 'L': 'C6H13NO2', 'I': 'C6H13NO2', 'N': 'C4H8N2O3',
      \ 'D': 'C4H7NO4', 'Q': 'C5H10N2O3', 'K': 'C6H14N2O2', 'E': 'C5H9NO4', 'M': 'C5H11NO2S',
      \ 'H': 'C6H9N3O2', 'F': 'C9H11NO2', 'R': 'C6H14N4O2', 'Y': 'C9H11NO3', 'W': 'C11H12N2O2',
      \ }
for [s:residue, s:formula] in items(s:free)
  call assert_equal(s:formula, peptide_mass#Calculate(s:residue).formula, s:residue)
endfor

call assert_equal('YGGFM', peptide_mass#Calculate(" ygg f\nm ").sequence)
function! s:Rejects(message, sequence, ...) abort
  try
    call peptide_mass#Calculate(a:sequence, a:0 ? a:1 : {})
    call assert_report('accepted: ' . a:sequence)
  catch
    call assert_equal('peptide_mass: ' . a:message, v:exception)
  endtry
endfunction
call s:Rejects('sequence is empty', ' ')
call s:Rejects('unknown amino acid: X', 'GXG')
call s:Rejects('disulfides needs two cysteines per bond', 'GCG', {'disulfides': 1})
call s:Rejects('disulfides needs two cysteines per bond', 'CC', {'disulfides': -1})

function! s:Output(command) abort
  return trim(execute(a:command))
endfunction
call assert_equal('CYIQNCPLG  C43H66N12O12S2  average 1007.193 g/mol  monoisotopic 1006.43646 Da  [M+H]+ 1007.4437  [M+2H]2+ 504.2255',
      \ s:Output('PeptideMass -amide -disulfides=1 CYIQNCPLG'))
call setline(1, 'Met-enkephalin: YGGFM')
call cursor(1, 18)
call assert_match('^YGGFM  C27H35N5O7S  average 573.665 g/mol', s:Output('PeptideMass'))
call assert_equal('peptide_mass: unknown option: -amid', s:Output('PeptideMass -amid G'))
call assert_equal(['-acetyl', '-amide'], peptide_mass#Complete('-a', '', 0))

call writefile(empty(v:errors) ? ['all tests passed'] : v:errors, '/dev/stdout', 'a')
execute 'cquit' empty(v:errors) ? 0 : 1
