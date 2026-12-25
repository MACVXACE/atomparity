# Changelog

## 0.2.0

### Added
- `--strict`: exit with code 2 if a requested reader is not installed.
- The web page checks local files without uploading them, has three built-in examples, reports incomplete residues, and shows how to read affected files with ProDy.
- Type information for the Python package.

### Changed
- One unreadable file no longer stops the others. It is reported, and the exit code is 2.
- Every reader gets the file under a plain `.cif` or `.pdb` name, so none fails because of `.ent`, `.mmcif`, `.gz` or capital letters.
- A reader that runs out of time gets a second try.
- `--timeout` accepts only positive numbers.
- The page warns about mmCIF files that end right after their last atom, which ProDy 2.6.1 does not read completely.

### Fixed
- A byte-order mark at the start of a PDB file hid its first atom.
- Damaged gzip files and infinite coordinates ended in a traceback. They now give one line and exit code 2.
- Readers could import a module of the same name from the current folder instead of the installed library.
- The web page's rule was wrong for mmCIF files in which no atom is unlabelled or labelled A.

The study results are unchanged.

## 0.1.0

First version: the command line tool, the study and the web page.
