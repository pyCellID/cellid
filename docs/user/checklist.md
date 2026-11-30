# Checklist before running Cell-ID

Each point avoids a pitfall found by the test suite.

- Use `bf_fl_mapping list`: pairing by acquisition time misreads the dates of most images
  (B10, B11).
- Check every parameter name in `parameters.txt`: misspelt names are ignored silently
  (B04), and a missing file means all defaults (B05).
- Give fluorescence images distinct three-letter prefixes per channel (C02), and flat
  images the prefix of their channel (C03).
- Pass dark and flat images as **lists** (`-D dark.txt`), never an image (B06).
- Avoid spaces in paths (C05), paths over 500 characters (B15) and lists over 1000
  images (B07).
- To measure the nucleus with a nuclear marker, give a third-image list (`-g`) with one
  line per fluorescence image (B19).
- Ask for `-l` explicitly if you need encoded masks (B13).
- Treat any exit code other than 0 as an error (C06).
- After the run, drop recombined buds (`xpos < 0`) and check `out_bf_fl_mapping`.
