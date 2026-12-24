/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.BinningIndexContent;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import htsjdk.tribble.Feature;
import htsjdk.tribble.index.tabix.TabixFormat;
import htsjdk.tribble.index.tabix.TabixIndex;
import htsjdk.tribble.index.tabix.TabixIndexCreator;
import htsjdk.tribble.util.LittleEndianOutputStream;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import static java.nio.charset.StandardCharsets.UTF_8;

/** Writes the per-stage decisions and retained diploid GT/DP/AD projection. */
final class BcfExomeOutput {
    private record Span(String getContig, int getStart, int getEnd) implements Feature {}

    private final TabixIndexCreator index = new TabixIndexCreator(TabixFormat.VCF);
    private final StringBuilder buffer = new StringBuilder();
    private final BufferedWriter sites, masks;
    private final BlockCompressedOutputStream vcf;
    private final List<String> names;
    private final int[] retained;
    long passed, masked;

    static BufferedWriter compressed(Path p) throws IOException {
        return new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(Files.newOutputStream(p)),UTF_8));
    }

    BcfExomeOutput(BufferedWriter sites, BufferedWriter masks, BlockCompressedOutputStream vcf,
                   List<String> names, int[] retained, String build, Set<String> contigs) throws IOException {
        this.sites = sites;
        this.masks = masks;
        this.vcf = vcf;
        this.names = names;
        this.retained = retained;
        sites.write("chrom\tpos\tref\talt\tstatus\treasons\tmissing\tdenominator\thom_ref\thet\thom_alt\thwe_p"
                +"\tbalance_pass\tdepth_masks\tcovered\tretained_samples\tcoverage_pass\n");
        masks.write("chrom\tpos\tref\talt\tsample\treason\n");
        buffer.append("##fileformat=VCFv4.2\n##reference=").append(build).append("\n##source=OmicsMatic-exome-qc\n");
        for (String chrom : contigs) buffer.append("##contig=<ID=").append(chrom).append(">\n");
        buffer.append("##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Observed ALT count after masking\">\n")
              .append("##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Called allele count after masking\">\n")
              .append("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Diploid genotype after masking\">\n")
              .append("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Original read depth\">\n")
              .append("##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Original allelic depths\">\n")
              .append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
        if (retained.length > 0) buffer.append("\tFORMAT");
        for (int i : retained) buffer.append('\t').append(names.get(i));
        line();
    }

    void audit(BcfExomeVcf v, BcfExomeQc.Decision d, String reasons, int covered, boolean coverage) throws IOException {
        sites.write(v.chrom+"\t"+v.pos+"\t"+v.ref+"\t"+v.alt+"\t"+(reasons.isEmpty() ? "PASS\t." : "FAIL\t"+reasons)
                +"\t"+d.missing()+"\t"+d.total()+"\t"+d.rr()+"\t"+d.het()+"\t"+d.aa()+"\t"+d.hwe()
                +"\t"+d.balanced()+"\t"+d.masks()+"\t"+covered+"\t"+retained.length+"\t"+coverage+"\n");
    }

    void mask(BcfExomeVcf v, int i) throws IOException {
        masked++;
        masks.write(v.chrom+"\t"+v.pos+"\t"+v.ref+"\t"+v.alt+"\t"+names.get(i)+"\t"
                +(v.dp[i] < 0 ? "MISSING_DP" : "LOW_DP")+"\n");
    }

    void variant(BcfExomeVcf v, boolean[] mask) throws IOException {
        int ac = 0, an = 0;
        for (int i : retained) if (!mask[i] && !v.gt[i].contains(".")) {
            ac += v.gt[i].charAt(0) + v.gt[i].charAt(2) - 2*'0';
            an += 2;
        }
        index.addFeature(new Span(v.chrom,v.pos,v.pos+v.ref.length()-1),vcf.getFilePointer());
        buffer.append(v.chrom).append('\t').append(v.pos).append('\t').append(v.id)
              .append('\t').append(v.ref).append('\t').append(v.alt)
              .append("\t.\tPASS\tAC=").append(ac).append(";AN=").append(an).append("\tGT:DP:AD");
        for (int i : retained) {
            buffer.append('\t').append(mask[i] || v.gt[i].contains(".") ? "./." : v.gt[i]);
            buffer.append(':'); depth(v.dp[i]);
            buffer.append(':'); depth(v.refDepth[i]);
            buffer.append(','); depth(v.altDepth[i]);
        }
        line();
        passed++;
    }

    private void depth(int n) {
        if (n < 0) buffer.append('.');
        else buffer.append(n);
    }

    private void line() throws IOException {
        vcf.write(buffer.append('\n').toString().getBytes(UTF_8));
        buffer.setLength(0);
    }

    void finish(Path dir) throws IOException {
        Files.writeString(dir.resolve("variant-count.txt"),passed+"\n");
        vcf.flush();
        var tbi = passed == 0 ? new TabixIndex(TabixFormat.VCF,List.of(),new BinningIndexContent[0])
                : (TabixIndex)index.finalizeIndex(vcf.getFilePointer());
        Path file = dir.resolve("variants.vcf.gz.tbi");
        try (var out = new LittleEndianOutputStream(new BlockCompressedOutputStream(Files.newOutputStream(file),file))) {
            tbi.write(out);
        }
    }
}
