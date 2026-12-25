/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import static org.jlinalg.cli.FollowupSupport.textReader;

/** Convert the quantized ALT expectations from the dosage readers to variant-major BED. */
final class PlinkHardCalls implements PlinkDsVcf.Sink {
    private static final int SCALE=16384;
    private final PlinkImportVcf samples;
    private final PlinkImportPanel panel;
    private final boolean[] keep;
    private final int limit;
    private final byte[] row;
    private long records, absent, uncertain, empty;

    private PlinkHardCalls(PlinkImportVcf samples,PlinkImportPanel panel,boolean[] keep,int limit) {
        this.samples=samples;
        this.panel=panel;
        this.keep=keep;
        this.limit=limit;
        row=new byte[(samples.samples()+3)/4];
    }

    private static BigDecimal threshold(Map<String,String> opts) throws IOException {
        try {
            var value=new BigDecimal(opts.getOrDefault("hard-call-threshold","0.1"));
            if (value.signum()>=0 && value.compareTo(BigDecimal.valueOf(0.5))<0) return value;
        } catch (NumberFormatException ex) {
            // Report invalid decimals and out-of-range values with the same recovery instructions.
        }
        throw new IOException("Set --hard-call-threshold to a decimal at least 0 and strictly below 0.5");
    }

    static boolean validate(Map<String,String> opts) throws IOException {
        boolean bgen=opts.containsKey("bgen"), vcf=opts.containsKey("vcf");
        if (bgen && (vcf || opts.containsKey("vcfs") || opts.containsKey("dosage")))
            throw new IOException("Use --bgen alone or choose --vcf with --dosage DS|GP");
        if (!bgen && (opts.containsKey("sample") || opts.containsKey("ref-mode")))
            throw new IOException("--sample and --ref-mode require --bgen");
        if (!bgen && !opts.containsKey("dosage")) {
            if (opts.containsKey("hard-call-threshold"))
                throw new IOException("Specify --bgen or --vcf with --dosage DS|GP to call dosages");
            return false;
        }
        if (bgen && !List.of("ref-first","ref-last").contains(opts.getOrDefault("ref-mode","")))
            throw new IOException("Check the BGEN allele order and specify --ref-mode ref-first or ref-last");
        if (opts.containsKey("sample") && opts.containsKey("sample-id"))
            throw new IOException("Omit --sample-id to preserve the FID and IID supplied by --sample");
        if (!bgen && (!vcf || !List.of("DS","GP").contains(opts.get("dosage"))))
            throw new IOException("For VCF dosages use one --vcf with --dosage DS or GP");
        for (String key:List.of("sites","variant-id","min-dp","max-dp","min-gq","half-call","pass-only","duplicate-ids"))
            if (opts.containsKey(key)) throw new IOException("--"+key+" applies only to VCF GT import. Filter dosages before conversion");
        threshold(opts);
        return true;
    }

    static void read(Map<String,String> opts,Map<String,Pin> pins,PlinkImportVcf samples,PlinkImportPanel panel,
                     Map<String,Object> meta,List<String> warnings) throws IOException {
        BigDecimal threshold=threshold(opts);
        int units=threshold.multiply(BigDecimal.valueOf(SCALE)).intValue();
        boolean bgen=pins.containsKey("bgen");
        var path=pins.get(bgen?"bgen":"vcf").path();
        String field=opts.get("dosage");
        PlinkHardCalls calls;
        if (bgen) {
            var sample=pins.containsKey("sample")?pins.get("sample").path():null;
            String order=opts.get("ref-mode");
            var ids=PlinkDsBgen.samples(path,sample,order);
            var keep=samples.roster(ids.stream().map(PlinkGlmInputs.Id::iid).toArray(String[]::new),sample==null?null:ids);
            calls=new PlinkHardCalls(samples,panel,keep,units);
            PlinkDsBgen.scan(path,sample,order,ids,calls,meta,warnings);
            if (sample!=null) warnings.add("Only Oxford FID and IID are imported. Rejoin sex and phenotype from the source if needed.");
        } else {
            try (var in=textReader(path)) {
                for (String line;(line=in.readLine())!=null && line.startsWith("##");) samples.metadata(line);
            }
            var ids=PlinkDsVcf.samples(path,field);
            var keep=samples.roster(ids.toArray(String[]::new),null);
            calls=new PlinkHardCalls(samples,panel,keep,units);
            PlinkDsVcf.scan(path,field,ids,false,calls,meta,warnings);
            warnings.add("VCF FILTER and quality flags were not applied. Pre-filter sites and genotypes before import."
                    +" A missing "+field+" field can fall back to a called GT. Inspect the fallback count.");
        }
        meta.put("dosage_source",bgen?"BGEN":field);
        meta.put("hard_call_threshold",threshold.toString());
        meta.put("hard_call_threshold_units",units);
        meta.put("input_samples",calls.keep.length);
        meta.put("samples",samples.samples());
        meta.put("records",calls.records);
        meta.put("candidate_input_missing",calls.absent);
        meta.put("candidate_uncertain_calls",calls.uncertain);
        meta.put("candidate_all_missing_sites",calls.empty);
        warnings.add("Hard calls discard dosage, probabilities and phase. Before duplicate-position exclusions, "
                +calls.absent+" selected genotypes lacked data and "+calls.uncertain+" exceeded the hard-call threshold."
                +" Check "+calls.empty+" all-missing sites and the missing counts in sites.tsv.gz before LD or COJO.");
    }

    @Override public void variant(String chromosome,String position,String id,String ref,String alt,String r2,
                                  double[] dosage) throws IOException {
        int chr=Integer.parseInt(chromosome), pos=Integer.parseInt(position);
        if (!PlinkImportVcf.validId(id) || pos==Integer.MAX_VALUE || dosage.length!=keep.length)
            throw new IOException("Check marker ID, position and sample count at autosomal record "+(records+1));
        samples.position(chr,pos);
        int missing=0, alternate=0, index=0;
        Arrays.fill(row,(byte)0);
        for (int i=0;i<keep.length;i++) {
            if (!keep[i]) continue;
            int code=1;
            if (Double.isNaN(dosage[i])) absent++;
            else {
                // The dosage readers already rounded to exact multiples of 2^-14.
                int units=(int)(dosage[i]*SCALE);
                int copies=(units+SCALE/2)/SCALE;
                if (Math.abs(units-copies*SCALE)<=limit) {
                    code=switch (copies) {case 0 -> 3; case 1 -> 2; case 2 -> 0;
                        default -> throw new IOException("Invalid ALT dosage at "+id);};
                    alternate+=copies;
                } else uncertain++;
            }
            if (code==1) missing++;
            row[index/4]|=(byte)(code<<((index%4)*2));
            index++;
        }
        if (missing==index) empty++;
        String[] fields={chromosome,position,id,ref,alt,".","."};
        panel.add(1,++records,chr,pos,fields,id,null,row,missing,alternate);
    }
}
