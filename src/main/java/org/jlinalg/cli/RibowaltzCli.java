/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;

final class RibowaltzCli {
    private RibowaltzCli() {}
    static final String HELP="""
        ribowaltz profile --reads READS.tsv[.gz] --annotation TRANSCRIPTS.tsv --out NEW
          Estimate P-site offsets, annotate sites and calculate independent per-sample frame counts.
        ribowaltz lengths --reads READS.tsv[.gz] --out NEW
          Report per-length, per-end CDS frame counts and filter decisions. Defaults to periodicity.
        ribowaltz offsets --reads READS.tsv[.gz] --out NEW
          Estimate temporary and corrected offsets from each sample's footprint-end distributions.
        ribowaltz apply --reads READS.tsv[.gz] --annotation TRANSCRIPTS.tsv --offsets OFFSETS.tsv --out NEW
          Place P-sites using corrected offsets supplied for each retained sample and length.
        Reads: sample, transcript, end5, end3, length, cds_start, cds_stop (1-based inclusive).
        Annotation: transcript, l_utr5, l_cds, l_utr3. TSVs may be gzip compressed.
        Instead of --reads supply --bams BAM_MANIFEST.tsv --annotation TRANSCRIPTS.tsv.
          BAM manifest has sample and bam columns. Use sense-strand transcriptome alignments.
          Optional --indel-threshold 5 --refseq-sep LITERAL to trim the reference ID at a separator.
        Filter: --length-filter none|periodicity|custom; --periodicity-threshold 50 percent
          or --min-length N --max-length N for custom. Each CDS endpoint needs a dominant frame.
        Offset inference: --start true|false --flanking 6 --extremity auto|5end|3end.
        Site placement: --write-sites false omits the per-read table while calculating both frame tables.
        """+RibowaltzOriginal.HELP;
    static int run(String[] arguments,PrintStream out,PrintStream err) {
        if (arguments.length==0 || Set.of("--help","-h","help").contains(arguments[0])) {out.print(HELP);return 0;}
        String op=arguments[0];
        var rest=Arrays.copyOfRange(arguments,1,arguments.length);
        if (op.equals("original")) return RibowaltzOriginal.run(rest,out,err);
        if (rest.length==1 && rest[0].equals("--help")) {out.print(HELP);return 0;}
        try {
            var keys=new HashSet<>(Set.of("reads","bams","annotation","indel-threshold","refseq-sep","out","length-filter",
                "min-length","max-length","periodicity-threshold","flanking","start"));
            switch (op) {
                case "profile" -> keys.addAll(List.of("extremity","write-sites"));
                case "offsets" -> keys.add("extremity");
                case "apply" -> keys.addAll(List.of("offsets","write-sites"));
                case "lengths" -> {}
                default -> throw new IllegalArgumentException("Unknown riboWaltz operation "+op);
            }
            var options=FollowupSupport.options(rest,keys);
            return VariantScoreAnalysis.execute("riboWaltz",op,options,out,err,
                (dir,manifest,warnings)->RibowaltzAnalysis.run(op,options,dir,manifest,warnings));
        } catch(IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage()+". See ribowaltz --help.");return 2;}
    }
}
