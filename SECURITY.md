# Security

Only the latest version gets fixes.

## Reporting a problem

Open an [issue](https://github.com/MACVXACE/atomparity/issues) that says you have found a security problem, without the details. You will get a private way to send them.

## What to expect from the tool

- **Command line.** The file is opened by the libraries you have installed, each in its own process. That keeps a crash contained, but it is not a sandbox. Treat files from people you don't trust as you would with those libraries directly. atomparity makes no network requests of its own.
- **Web page.** A file you drop or choose is read in your browser and not sent anywhere. Looking up a PDB ID downloads that entry from `files.rcsb.org`.
