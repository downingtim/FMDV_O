#!/usr/bin/env bash
# view_alignment_region.sh
# Usage: ./view_alignment_region.sh alignment.fasta START END [WIDTH]
# Example: ./view_alignment_region.sh aln.fasta 100 250 80

if [ "$#" -lt 3 ]; then
  echo "Usage: $0 alignment.fasta START END [WIDTH]"
  exit 1
fi

ALN="$1"
START="$2"
END="$3"
WIDTH="${4:-80}"   # default wrap width

if ! [ -f "$ALN" ]; then echo "Alignment file not found: $ALN"; exit 1; fi
if ! [[ "$START" =~ ^[0-9]+$ && "$END" =~ ^[0-9]+$ && $END -ge $START ]]; then
  echo "START and END must be integers, and END >= START"
  exit 1
fi

awk -v start="$START" -v end="$END" -v width="$WIDTH" '
BEGIN{
  FS="\n"; RS=">"; ORS="";
  ESC = sprintf("%c",27);
  RED = ESC "[31m";
  GREEN = ESC "[32m";
  YEL = ESC "[33m";
  BOLD = ESC "[1m";
  RESET = ESC "[0m";
}
NR>1{
  header = $1;
  gsub(/\n.*/,"",header); # keep only first line of header after >
  name = header;
  seq = "";
  # get rest of record (lines after header)
  sub(/^[^\n]*\n/,"");
  seq = $0;
  gsub(/\n/,"",seq);
  # store
  names[++n] = name;
  seqs[n] = seq;
  if (length(name) > maxname) maxname = length(name);
}
END{
  if(n==0){ print "No sequences found\n"; exit }
  # ensure sequences long enough
  for(i=1;i<=n;i++){
    if(length(seqs[i]) < end){
      fprintf("Warning: sequence %s shorter (%d) than requested end (%d)\n", names[i], length(seqs[i]), end) > "/dev/stderr"
    }
  }

  regionLen = end - start + 1;
  chunks = int((regionLen + width - 1) / width);

  for(c=0;c<chunks;c++){
    segStart = start + c*width;
    segEnd = segStart + width - 1;
    if(segEnd > end) segEnd = end;
    segLen = segEnd - segStart + 1;

    # print chunk header
    printf("%s%sRegion %d-%d%s\n", BOLD, YEL, segStart, segEnd, RESET);

    # compute consensus for this chunk
    for(pos=0; pos<segLen; pos++){
      delete counts;
      for(i=1;i<=n;i++){
        idx = segStart + pos;
        base = substr(seqs[i], idx, 1);
        if(base=="") base = "-";
        counts[base]++;
        order[pos][base] = 1;
      }
      # choose consensus (max count), break ties by A,C,G,T,-
      best=""; bestc=-1;
      split("A C G T U N a c g t u n - .", tieorder, " ");
      for(k in counts){
        if(counts[k] > bestc){ best = k; bestc = counts[k] }
      }
      # tie-breaker using tieorder
      if(bestc>0){
        for(ti=1; ti<=length(tieorder); ti++){
          tb = tieorder[ti];
          if(counts[tb] && counts[tb]==bestc){ best=tb; break }
        }
      }
      consensus[pos+1] = (best==""? "-" : best);
    }

    # print sequences
    for(i=1;i<=n;i++){
      # pad name
      pad = maxname - length(names[i]) + 1;
      printf("%s", names[i]);
      for(p=0;p<pad;p++) printf(" ");
      # print substring with coloring: green consensus, red mismatches
      out = "";
      for(pos=0; pos<segLen; pos++){
        idx = segStart + pos;
        b = substr(seqs[i], idx, 1);
        if(b=="") b="-";
        cons = consensus[pos+1];
        if(toupper(b) == toupper(cons)){
          out = out cons; # print without color for matching (keeps terminal cleaner)
        } else {
          out = out sprintf("%s%s%s", RED, b, RESET);
        }
      }
      printf("%s\n", out);
    }

    # print consensus line
    # pad spaces same as names
    for(p=0;p<maxname+1;p++) printf(" ");
    consline = "";
    for(pos=0; pos<segLen; pos++){
      cbase = consensus[pos+1];
      consline = consline sprintf("%s%s%s", GREEN, cbase, RESET);
    }
    printf("%s\n\n", consline);
  }
}
' "$ALN"
