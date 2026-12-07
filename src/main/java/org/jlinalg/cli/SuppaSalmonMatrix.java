/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.FollowupSupport.*;

/** Assemble magnitude-preserving, ID-keyed transcript TPMs for SUPPA. */
final class SuppaSalmonMatrix {
    private SuppaSalmonMatrix() {}
    private static final Pattern ENSEMBL_VERSION=Pattern.compile("^(ENS[A-Z]*T[0-9]+)\\.[0-9]+(_PAR_Y)?$");
    private record Sample(String id,Path quant) {}
    private record Target(String original,long length,int index,double[] tpm) {}
    static void write(Map<String,String> options,Path products,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path sampleFile=SuppaCli.input(options,"samples");
        boolean stable=switch(options.getOrDefault("transcript-ids","exact")) {
            case "exact" -> false;
            case "ensembl-stable" -> true;
            default -> throw new IllegalArgumentException("--transcript-ids must be exact or ensembl-stable");
        };
        List<Sample> samples=new ArrayList<>();
        Set<String> names=new HashSet<>();
        try(var in=textReader(sampleFile)) {
            if(!"sample\tquant".equals(in.readLine())) throw new IOException("Expected sample and quant columns in the tab-separated manifest.");
            for(String row;(row=in.readLine())!=null;) {
                String[] f=row.split("\t",-1);
                if(f.length!=2 || f[0].isBlank() || f[1].isBlank() || !names.add(f[0]))
                    throw new IOException("Supply a unique sample ID and one quant.sf path per manifest row.");
                Path q=sampleFile.toAbsolutePath().getParent().resolve(f[1]).normalize();
                if(!Files.exists(q)) throw new NoSuchFileException("Missing quantification for "+f[0]+" at "+q);
                if(!Files.isRegularFile(q)) throw new IOException("Expected a regular quant.sf for "+f[0]);
                samples.add(new Sample(f[0],q));
            }
        }
        if(samples.isEmpty()) throw new IOException("Sample manifest contains no libraries.");
        Map<String,Target> targets=new LinkedHashMap<>();
        Map<String,String> hashes=new LinkedHashMap<>();
        for(int j=0;j<samples.size();j++) {
            Sample sample=samples.get(j);
            hashes.put(sample.id,hash(sample.quant));
            try(var in=textReader(sample.quant)) {
                if(!"Name\tLength\tEffectiveLength\tTPM\tNumReads".equals(in.readLine()))
                    throw new IOException("Expected the Salmon quant.sf header for "+sample.id);
                var seen=new BitSet();
                for(String row;(row=in.readLine())!=null;) {
                    String[] f=row.split("\t",-1);
                    if(f.length!=5 || f[0].isBlank()) throw new IOException("Invalid Salmon row in "+sample.id);
                    String id=stable?ENSEMBL_VERSION.matcher(f[0]).replaceFirst("$1$2"):f[0];
                    double tpm=finite(f[3],"Salmon TPM");
                    long length=Long.parseLong(f[1]);
                    if(tpm<0 || length<1) throw new IOException("Invalid TPM or length for "+f[0]+" in "+sample.id);
                    Target target=targets.get(id);
                    if(target==null) {
                        if(j!=0) throw new IOException("Unexpected transcript "+id+" in "+sample.id+". Quantify the same reference in each sample.");
                        target=new Target(f[0],length,targets.size(),new double[samples.size()]);
                        targets.put(id,target);
                    }
                    if(!target.original.equals(f[0]) || target.length!=length)
                        throw new IOException("Transcript ID collision or reference mismatch for "+id+" in "+sample.id+". Inspect versions and lengths.");
                    if(seen.get(target.index)) throw new IOException("Duplicate transcript "+id+" in "+sample.id);
                    seen.set(target.index);target.tpm[j]=tpm;
                }
                if(seen.cardinality()!=targets.size() || targets.isEmpty()) throw new IOException("Incomplete transcript axis in "+sample.id+". Supply complete quant.sf files from the same reference.");
            }
        }
        int renamed=0;
        try(var out=Files.newBufferedWriter(products.resolve("expression.tsv"));var ids=Files.newBufferedWriter(products.resolve("transcript-ids.tsv"))) {
            out.write(String.join("\t",samples.stream().map(Sample::id).toList()));out.write('\n');
            ids.write("quant_id\texpression_id\ttranscript_length\n");
            for(var entry:targets.entrySet()) {
                String id=entry.getKey();Target target=entry.getValue();
                ids.write(target.original+"\t"+id+"\t"+target.length+"\n");
                out.write(id);
                for(double v:target.tpm) {out.write('\t');out.write(Double.toString(v));}
                out.write('\n');
                if(!id.equals(target.original)) renamed++;
            }
        }
        if(stable) warnings.add("Explicit Ensembl stable-ID matching removed version suffixes from "+renamed+
                " transcript IDs. Inspect transcript-ids.tsv and confirm the annotation is appropriate for the quantified libraries.");
        manifest.put("salmon_file_sha256_by_sample",hashes);manifest.put("samples",samples.size());
        manifest.put("transcripts",targets.size());manifest.put("changed_ids",renamed);
    }
}
