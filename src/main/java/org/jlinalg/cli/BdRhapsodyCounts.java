/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Quantify corrected gene expression and partition measured cells by supplied labels. */
final class BdRhapsodyCounts {
    private BdRhapsodyCounts() {}
    private record Call(String tag,String sample) {
        String group() {
            return tag.equals("Multiplet") || tag.equals("Undetermined") ? "Multiplet_and_Undetermined" : tag;
        }
    }

    private static Map<String,Call> assignments(Path path,String species) throws IOException {
        var calls=new TreeMap<String,Call>();
        var names=new HashMap<String,String>();
        try (var input=FollowupSupport.textReader(path)) {
            String line;
            do { line=input.readLine(); } while (line!=null && line.startsWith("#"));
            if (!"Cell_Index,Sample_Tag,Sample_Name".equals(line))
                throw new IOException("Expected Cell_Index,Sample_Tag,Sample_Name in the tag table");
            int n=0;
            while ((line=input.readLine())!=null) {
                n++;
                String[] fields=line.split(",",-1);
                if (fields.length!=3 || line.indexOf('"')>=0 || line.indexOf('\ufffd')>=0
                        || line.chars().anyMatch(Character::isISOControl)
                        || Arrays.stream(fields).anyMatch(s->s.isBlank() || !s.equals(s.strip())))
                    throw new IOException("Use three unquoted, nonblank tag fields at data row "+n);
                String cell=fields[0],tag=fields[1],sample=fields[2];
                if (!tag.equals("Multiplet") && !tag.equals("Undetermined")
                        && !tag.matches("SampleTag[0-9]{2}_"+(species.equals("human")?"hs":"mm")))
                    throw new IOException("Check tag and species at tag row "+n);
                if (calls.putIfAbsent(cell,new Call(tag,sample))!=null)
                    throw new IOException("Repeated cell at tag row "+n);
                String prior=names.putIfAbsent(tag,sample);
                if (prior!=null && !sample.equals(prior))
                    throw new IOException("Conflicting names for the same tag at tag row "+n);
            }
        }
        return calls;
    }

    private static final class Observation implements BdMatrix.CountConsumer {
        final BitSet pooled,group,mitochondrial;
        long molecules,mt;
        int detected;

        Observation(BitSet pooled,BitSet group,BitSet mitochondrial) {
            this.pooled=pooled;
            this.group=group;
            this.mitochondrial=mitochondrial;
        }

        public void accept(int gene,int count) {
            molecules=Math.addExact(molecules,count);
            detected++;
            if (mitochondrial.get(gene)) mt=Math.addExact(mt,count);
            pooled.set(gene);
            group.set(gene);
        }

        String percent() {
            return molecules==0 || mitochondrial.isEmpty()?"NA":Double.toString(100.0*mt/molecules);
        }

        String decision(String qc,boolean removeMultiplets,Call call) {
            if (molecules==0) return "empty";
            if (removeMultiplets && call.tag.equals("Multiplet")) return "multiplet";
            // mt / molecules > 1/5 without multiplying large counts.
            if (!qc.equals("none") && mt>molecules/5) return "over_20_percent_mt";
            if (qc.equals("p051-molecules") && molecules>300) return "over_300_molecules";
            if (qc.equals("p051-features") && detected>300) return "over_300_features";
            return "keep";
        }
    }

    private static final class Group {
        final BitSet genes=new BitSet();
        final List<Integer> retained=new ArrayList<>();
        final List<Long> depth=new ArrayList<>(),detected=new ArrayList<>();
        long total,entries;

        void add(int column,Observation observed,boolean keep) {
            total=Math.addExact(total,observed.molecules);
            entries=Math.addExact(entries,observed.detected);
            depth.add(observed.molecules);
            detected.add((long)observed.detected);
            if (keep) retained.add(column);
        }

        private static double median(List<Long> values) {
            values.sort(Long::compareTo);
            int n=values.size();
            return values.get((n-1)/2)*0.5+values.get(n/2)*0.5;
        }

        void write(String name,Writer writer) throws IOException {
            int size=depth.size();
            if (size==0) return;
            writer.write(name+"\t"+size+"\t"+total+"\t"+((double)total/size)+"\t"+median(depth)
                    +"\t"+((double)entries/size)+"\t"+median(detected)+"\t"+genes.cardinality()+"\n");
        }
    }

    static Map<String,Long> summarize(Map<String,Path> files,Path matrix,Path output,String species,
                                      String qc,boolean removeMultiplets,boolean split,
                                      List<String> warnings) throws IOException {
        var table=BdMatrix.read(matrix);
        Map<String,Call> calls=files.containsKey("calls")?assignments(files.get("calls"),species):Map.of();
        var cells=table.cells();
        if (files.containsKey("calls") && !calls.keySet().equals(new HashSet<>(cells)))
            throw new IOException("Supply exactly one tag assignment per matrix cell with matching identifiers");
        var result=new TreeMap<String,Long>();
        if (files.containsKey("tag-reads")) {
            var predicted=BdTagCalls.call(files.get("tag-reads"),output,warnings);
            if (!predicted.keySet().equals(calls.keySet()))
                throw new IOException("Match each tag read row to exactly one assigned cell");
            long matched=0;
            try (var w=Files.newBufferedWriter(output.resolve("tag-comparison.tsv"))) {
                w.write("cell\tsupplied\texperimental\tmatch\n");
                for (String cell:cells) {
                    String supplied=calls.get(cell).tag,model=predicted.get(cell);
                    boolean same=supplied.equals(model);
                    if (same) matched++;
                    w.write(cell+"\t"+supplied+"\t"+model+"\t"+same+"\n");
                }
            }
            result.put("tag_matches",matched);
            result.put("tag_differences",cells.size()-matched);
            warnings.add("WARNING. Experimental tag calls differ for "+(cells.size()-matched)+" of "
                    +cells.size()+" cells. Only the supplied labels determine groups and filtering.");
        }
        var mtGenes=new BitSet();
        String prefix=species.equals("human")?"MT-":"mt-";
        var genes=table.genes();
        for (int i=0;i<genes.size();i++) if (genes.get(i).startsWith(prefix)) mtGenes.set(i);
        if (mtGenes.isEmpty()) {
            if (!qc.equals("none"))
                throw new IOException("No "+prefix+" features. Check species and gene symbols before mitochondrial filtering");
            warnings.add("WARNING. No "+prefix+" features in the panel. Mitochondrial content cannot be assessed.");
        }
        var all=new Group();
        var groups=new TreeMap<String,Group>();
        var unassigned=new Call("Unassigned","Unassigned");
        long mt=0;
        try (var w=Files.newBufferedWriter(output.resolve("cells.tsv"))) {
            w.write("cell\ttag\tsample\tmolecules\tdetected\tmitochondrial\tpercent_mt\tdecision\n");
            for (int i=0;i<cells.size();i++) {
                String id=cells.get(i);
                var call=calls.getOrDefault(id,unassigned);
                var group=groups.computeIfAbsent(call.group(),k->new Group());
                var row=new Observation(all.genes,group.genes,mtGenes);
                table.forEachCount(i,row);
                mt=Math.addExact(mt,row.mt);
                String decision=row.decision(qc,removeMultiplets,call);
                boolean keep=decision.equals("keep");
                all.add(i,row,keep);
                group.add(i,row,keep);
                result.merge("decision_"+decision,1L,Long::sum);
                result.merge("tag_"+call.tag,1L,Long::sum);
                w.write(id+"\t"+call.tag+"\t"+call.sample+"\t"+row.molecules+"\t"+row.detected
                        +"\t"+row.mt+"\t"+row.percent()+"\t"+decision+"\n");
            }
        }
        try (var w=Files.newBufferedWriter(output.resolve("metrics.tsv"))) {
            w.write("group\tcells\tmolecules\tmean_molecules\tmedian_molecules\tmean_detected\tmedian_detected\ttargets\n");
            all.write("All_Cells",w);
            if (!calls.isEmpty())
                for (var pair:groups.entrySet()) pair.getValue().write(pair.getKey(),w);
        }
        result.put("cells",(long)cells.size());
        result.put("features",(long)genes.size());
        result.put("mitochondrial_features",(long)mtGenes.cardinality());
        result.put("mitochondrial",mt);
        result.put("molecules",all.total);
        result.put("nonzero",all.entries);
        result.put("output_rows",(long)all.retained.size());
        if (result.containsKey("decision_empty"))
            warnings.add("WARNING. Zero-depth cells have undefined mitochondrial percentages and were excluded.");
        if (result.containsKey("tag_Undetermined"))
            warnings.add("WARNING. Undetermined labels remain separate in cells.tsv and share a matrix with surviving multiplets.");
        if (all.retained.size()<cells.size())
            warnings.add("WARNING. Metrics describe the input. Inspect decisions in cells.tsv for retained cells.");
        if (!all.retained.isEmpty()) {
            if (split) {
                var base=Files.createDirectory(output.resolve("groups"));
                for (var entry:groups.entrySet()) {
                    var retained=entry.getValue().retained;
                    if (retained.isEmpty()) warnings.add("WARNING. No retained cells for "+entry.getKey()+". Matrix omitted.");
                    else table.write(base.resolve(entry.getKey()),retained);
                }
            } else if (!qc.equals("none") || removeMultiplets)
                table.write(output.resolve("retained"),all.retained);
        }
        return result;
    }
}
