# Which CRAM in S3 belongs to a bioassay. Sourced by get_crams.sh, which
# slices in place or downloads whole depending on whether the object has an
# index -- the rule below decides WHICH object, never which route, so the two
# can never end up on different files for the same sample.
#
# A bioassay can have several CRAM objects, sometimes spread across prefixes
# -- an earlier alignment in one and a re-alignment in another. The newest
# wins, and "newest" is the _YYYYMMDD stamp in the object name rather than
# S3's LastModified, which a copy or a restore resets.
#
# Taking the newest matters beyond tidiness: a superseded alignment can carry
# an @RG SM tag naming a DIFFERENT donor, and bcftools mpileup copies SM into
# the VCF, which reports one donor's genotypes under another's name. That is
# what happened with BA_P5G8YSWE, whose 2025-05-03 alignment is tagged
# BA_3QEZG9N8 (RR199 normal).
#
# The harmonized CRAMs are spread across more than one bucket and prefix, so
# every one of these is searched for every bioassay and the newest object
# wins. Keeping the list here rather than in each script is what makes the
# two agree: a prefix added for downloading is searched for slicing too.
S3_CRAM_PREFIXES=(
  "s3://bti-private-us-east-1-prd-fonseca-lab/rare-brain-tumor-program/harmonized"
  "s3://bti-private-us-east-1-prd-fonseca-lab/harmonized"
  "s3://bti-private-us-east-1-prd-gilbert-lab/harmonized"
)

# s3_cram_plan PROFILE REQUIRE_INDEX FILTER_FILE PREFIX [PREFIX...]
#   REQUIRE_INDEX  1 to consider only CRAMs that have a .crai beside them
#                  (slicing seeks through the index and cannot work without
#                  one); 0 to take the newest either way and let the caller
#                  index it afterwards.
#   FILTER_FILE    file of bioassay ids, one per line, to restrict to; "-"
#                  or an empty file means every bioassay found.
#
# Writes one tab-separated line per bioassay on stdout:
#   bioassay  cram  cram_size  crai_or_dash  crai_size  prefix
# in bioassay order. Progress goes to stderr, so the caller can capture
# stdout whole.
s3_cram_plan () {
  local profile="$1" require_index="$2" filter_file="$3"; shift 3
  local listing; listing="$(mktemp)"
  local err; err="$(mktemp)"
  local src out status
  for src in "$@"; do
    echo "    listing ${src}/" >&2
    # A prefix holding nothing is a normal result here, and aws reports it as
    # a non-zero exit with nothing on stderr. An expired token or a denied
    # bucket is NOT: discarding those turned "I could not look" into "there
    # is nothing here", and the search then settled on an older CRAM from a
    # prefix it could read -- the superseded alignment this function exists
    # to avoid. Only the empty-listing case is tolerated.
    out="$(aws s3 ls "${src}/" --profile "$profile" 2>"$err")" && status=0 || status=$?
    if [[ $status -ne 0 && -s "$err" ]]; then
      echo "aws s3 ls ${src}/ failed (exit ${status}):" >&2
      sed 's/^/      /' "$err" >&2
      echo "    Refusing to continue: a prefix that cannot be listed is not a" >&2
      echo "    prefix that is empty, and the newest CRAM may be in it." >&2
      rm -f "$listing" "$err"
      return 1
    fi
    printf '%s\n' "$out" |
      awk -v src="$src" 'NF >= 4 {print $1"\t"$2"\t"$3"\t"$4"\t"src}' >> "$listing"
  done
  rm -f "$err"

  awk -F'\t' -v require_index="$require_index" -v filter_file="$filter_file" '
    BEGIN {
      use_filter = 0
      if (filter_file != "-" && filter_file != "") {
        while ((getline line < filter_file) > 0)
          if (line != "") { want[line] = 1; use_filter = 1 }
      }
    }
    {
      name = $4
      if (name ~ /\.cram\.crai$/) { crai_size[$5 "\t" name] = $3; next }
      if (name !~ /\.cram$/) next
      if (match(name, /^B[AS]_[A-Za-z0-9]+/) == 0) next
      ba = substr(name, RSTART, RLENGTH)
      if (use_filter && !(ba in want)) next
      # The _YYYYMMDD stamp when the name carries one; an unstamped object
      # scores 0 and so sorts below any that is stamped, falling back to
      # LastModified against other unstamped objects.
      stamp = 0
      # The six digits are written out rather than as {6}: mawk, which is
      # /usr/bin/awk on stock Ubuntu, panics on an interval expression.
      if (match(name, /_(19|20)[0-9][0-9][0-9][0-9][0-9][0-9]([^0-9]|$)/))
        stamp = substr(name, RSTART + 1, 8) + 0
      rank = sprintf("%08d %s %s", stamp, $1, $2)
      cand[ba, ++n[ba]] = rank "\t" name "\t" $3 "\t" $5
    }
    END {
      for (ba in n) {
        best = ""; best_rank = ""
        for (i = 1; i <= n[ba]; i++) {
          split(cand[ba, i], f, "\t")
          if (require_index == 1 && !((f[4] "\t" f[2] ".crai") in crai_size)) continue
          if (best == "" || f[1] > best_rank) { best = cand[ba, i]; best_rank = f[1] }
        }
        if (best == "") {
          # Reported rather than passed over: a bioassay whose CRAMs all lack
          # an index is a different problem from one with no CRAM at all, and
          # the caller cannot tell them apart from an empty plan.
          print "    no .crai beside any CRAM for " ba ", skipped" > "/dev/stderr"
          continue
        }
        split(best, f, "\t")
        k = f[4] "\t" f[2] ".crai"
        if (k in crai_size) printf "%s\t%s\t%s\t%s\t%s\t%s\n", ba, f[2], f[3], f[2] ".crai", crai_size[k], f[4]
        else                printf "%s\t%s\t%s\t%s\t%s\t%s\n", ba, f[2], f[3], "-", 0, f[4]
      }
    }' "$listing" | sort -k1,1
  rm -f "$listing"
}
