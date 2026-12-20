# Development version

Unless the user instructs otherwise, bump the development version once per
merge into `main`, including fast-forward and squash merges.

Start from the version on `main` immediately before the merge. Increment the
fourth component by one, leaving the first three unchanged. For example,
`0.1.0` becomes `0.1.0.1`, then `0.1.0.2` on the next merge.

Keep `Version` in `DESCRIPTION` and the current unreleased heading in
`NEWS.md` in sync. If the incoming branch already includes the expected
bump, keep it and skip a second increment.
