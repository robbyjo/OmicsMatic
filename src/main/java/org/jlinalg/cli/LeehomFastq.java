/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.fastq.FastqReader;
import htsjdk.samtools.fastq.FastqRecord;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.GZIPOutputStream;

/** Source FASTQ routing in input order, preserving the full read name in single-end mode. */
final class LeehomFastq {
    private LeehomFastq() {}

    static void process(Path first, Path second, Path dir, LeehomKernel kernel, LeehomProcess.Tally tally,
                        LeehomProcess.Selection cut, boolean multiDriver) throws IOException {
        boolean paired=second!=null;
        try (var r1 = new FastqReader(first.toFile());
             var r2 = paired ? new FastqReader(second.toFile()) : null;
             var single=output(dir,"reads.fq.gz");
             var fail=output(dir,"reads.fail.fq.gz");
             var left=paired ? output(dir,"reads_r1.fq.gz") : null;
             var right=paired ? output(dir,"reads_r2.fq.gz") : null;
             var failedLeft=paired ? output(dir,"reads_r1.fail.fq.gz") : null;
             var failedRight=paired ? output(dir,"reads_r2.fail.fq.gz") : null;
             var selected=cut.enabled() ? output(dir,"eligible-merged.fq.gz") : null) {
            while (r1.hasNext()) {
                FastqRecord a=r1.next();
                if (!paired) {
                    var result = kernel.single(a.getReadString(),a.getBaseQualityString());
                    tally.count(result,false,0);
                    if (result.code()!=' ') print(fail,a.getReadName(),a.getReadString(),a.getBaseQualityString());
                    else if (result.sequence().isEmpty()) print(single,a.getReadName(),a.getReadString(),a.getBaseQualityString());
                    else print(single,a.getReadName(),result.sequence(),result.quality());
                    continue;
                }
                if (!r2.hasNext()) throw new IOException("Second FASTQ ended before the matching mate for "+a.getReadName());
                FastqRecord b = r2.next();
                String name=pairName(a.getReadName(),"/1");
                if (!name.equals(pairName(b.getReadName(),"/2")))
                    throw new IOException("Nonmatching FASTQ mates "+a.getReadName()+" and "+b.getReadName());
                // The historical multi writer routes on normalized names but writes the original deflines.
                String firstName=multiDriver ? a.getReadName() : name;
                String secondName=multiDriver ? b.getReadName() : name;
                var result = kernel.pair(a.getReadString(),a.getBaseQualityString(),b.getReadString(),b.getBaseQualityString());
                tally.count(result,true,Math.max(a.getReadLength(),b.getReadLength()));
                if (result.code()==' ' && !result.sequence().isEmpty()) {
                    print(single,firstName,result.sequence(),result.quality());
                    if (selected!=null && tally.admit(result,cut)) print(selected,firstName,result.sequence(),result.quality());
                } else {
                    print(result.code()==' ' ? left : failedLeft,firstName+"/1",a.getReadString(),a.getBaseQualityString());
                    print(result.code()==' ' ? right : failedRight,secondName+"/2",b.getReadString(),b.getBaseQualityString());
                }
            }
            if (paired && r2.hasNext()) throw new IOException("Second FASTQ contains extra reads after the first FASTQ ended");
        }
    }

    private static String pairName(String header, String suffix) {
        int firstSpace=header.indexOf(' ');
        String name=firstSpace<0 ? header : header.substring(0,firstSpace);
        return name.endsWith(suffix) ? name.substring(0,name.length()-suffix.length()) : name;
    }

    private static BufferedWriter output(Path dir,String name) throws IOException {
        return new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(Files.newOutputStream(dir.resolve(name))),
                StandardCharsets.UTF_8));
    }

    private static void print(BufferedWriter out,String name,String sequence,String quality) throws IOException {
        out.write('@'); out.write(name); out.write('\n');
        out.write(sequence); out.write("\n+\n");
        out.write(quality); out.write('\n');
    }
}
