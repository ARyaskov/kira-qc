# FastQC compatibility

The duplication and overrepresentation modules use the first 50 bases of
each read as the sequence key by default. Set `--dup-length` to choose a
different comparison length from 1 through 1024. Reads shorter than the
comparison length contribute their full sequence.
