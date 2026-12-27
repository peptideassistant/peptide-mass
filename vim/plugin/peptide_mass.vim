" peptide-mass.vim - formula and mass of the peptide sequence under the cursor
" License: MIT

if exists('g:loaded_peptide_mass') || v:version < 800 || !has('float')
  finish
endif
let g:loaded_peptide_mass = 1

command! -nargs=* -complete=customlist,peptide_mass#Complete PeptideMass
      \ call peptide_mass#Command([<f-args>])
