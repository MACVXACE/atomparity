# Security

Only the latest version gets fixes.

## Reporting a problem

[Report it privately on GitHub](https://github.com/MACVXACE/atomparity/security/advisories/new). Please don't open a public issue for it.

## What to expect from the tool

- **Command line.** The file is opened by the libraries you have installed, each in its own process. That keeps a crash contained, but it is not a sandbox. Treat files from people you don't trust as you would with those libraries directly. atomparity makes no network requests of its own.
- **Web page.** A file you drop or choose is read in your browser and not sent anywhere. Looking up a PDB ID downloads that entry from `files.rcsb.org`.
