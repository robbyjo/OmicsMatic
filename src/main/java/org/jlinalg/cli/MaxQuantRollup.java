/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.MaxQuantEvidence.Parts;
import org.jlinalg.cli.MaxQuantEvidence.Policy;

/** P144. Sum already assigned, exported TMT10 reporter measurements without normalization. */
final class MaxQuantRollup {
    private MaxQuantRollup() {}
    static final String[] NAMES = new String[30];
    private static final String[] FLAGS = {"Reverse","Potential contaminant","Only identified by site"};
    static {
        for (int i=0;i<10;i++) {
            NAMES[i] = "Reporter intensity "+(i+1);
            NAMES[i+10] = "Reporter intensity corrected "+(i+1);
            NAMES[i+20] = "Reporter intensity count "+(i+1);
        }
    }

    static final class Signal {
        final double[] values = new double[30];

        void add(Signal source) throws IOException {
            for (int i=0;i<values.length;i++) {
                values[i] += source.values[i];
                if (!Double.isFinite(values[i]) || i>=20 && values[i]>Integer.MAX_VALUE)
                    throw new IOException("Reporter sum exceeds supported range");
            }
        }
        boolean empty() {
            for (double value : values) if (value!=0) return false;
            return true;
        }
        void write(Writer out) throws IOException {
            for (int i=0;i<values.length;i++)
                out.write("\t"+(i<20 ? Double.toString(values[i]) : Integer.toString((int)values[i])));
            out.write("\n");
        }
        static Signal read(MaxQuantTable t) throws IOException {
            var s = new Signal();
            for (int i=0;i<30;i++) s.values[i]=i<20?t.number(NAMES[i]):t.id(NAMES[i]);
            return s;
        }
    }

    private static final class Peptide {
        final boolean unique;
        final Set<Integer> groups = new HashSet<>();
        final Signal signal;
        final Parts parts;
        boolean assigned;

        Peptide(MaxQuantTable table, Signal signal, Parts parts) throws IOException {
            this.signal = signal;
            this.parts = parts;
            String flag = table.get("Unique (Groups)");
            table.require(flag.equals("yes") || flag.equals("no"),"Expected yes or no in Unique (Groups)");
            unique = flag.equals("yes");
            for (int g : table.ids("Protein group IDs")) groups.add(g);
            table.require(!groups.isEmpty() && (!unique || groups.size()==1),"Inconsistent unique peptide assignment");
        }
    }

    private static void count(Map<String,Long> totals, String key) {
        totals.merge(key,1L,Long::sum);
    }


    private record Evidence(int peptideId, Signal signal, boolean linked) {}

    private static Map<Integer,Evidence> evidence(Path path, Map<String,Long> totals,
                                                     Map<Integer,MaxQuantSpectra.Linked> spectra,
                                                     MaxQuantEvidence.Types types) throws IOException {
        var result = new HashMap<Integer,Evidence>();
        var matchIds = new HashSet<Integer>();
        try (var table = new MaxQuantTable(path)) {
            table.need("id","Peptide ID","MS/MS IDs","Type");
            table.reporters(NAMES);
            while (table.next()) {
                int id = table.id("id");
                int[] links = table.ids("MS/MS IDs");
                int peptide = table.id("Peptide ID");
                Signal signal;
                if (spectra!=null && links.length>0) {
                    var reconstructed = spectra.remove(id);
                    table.require(reconstructed!=null && reconstructed.peptide()==peptide,
                            "Spectrum-to-evidence assignment disagrees for "+id);
                    var expected = new HashSet<>(reconstructed.matches());
                    for (int match : links) table.require(expected.remove(match),"Unmatched MS/MS id "+match);
                    table.require(expected.isEmpty(),"Incomplete MS/MS links for "+id);
                    signal = reconstructed.signal();
                    count(totals,"reconstructed_features");
                } else {
                    signal = Signal.read(table);
                }
                String type = table.get("Type");
                types.add(type,links.length>0,signal);
                table.require(result.putIfAbsent(id,new Evidence(peptide,signal,links.length>0))==null,
                        "Duplicate evidence id "+id);
                for (int match : links)
                    table.require(matchIds.add(match),"Duplicate spectrum match id "+match);
                count(totals,"evidence");
                if (links.length==0) {
                    count(totals,"evidence_without_msms");
                    if (!signal.empty()) {
                        table.require(Arrays.asList(table.token("Type").split("-", -1)).contains("MATCH"),"Unlinked signal without a match type");
                        count(totals,"unlinked_with_signal");
                    }
                }
            }
        }
        if (spectra!=null && !spectra.isEmpty()) throw new IOException("MS/MS entries without corresponding evidence");
        totals.put("linked_spectra",(long)matchIds.size());
        return result;
    }

    private static Signal fromEvidence(MaxQuantTable table, Map<Integer,Evidence> remaining, int peptide,
                                       Policy policy, Parts parts) throws IOException {
        Signal signal = new Signal();
        for (int id : table.ids("Evidence IDs")) {
            Evidence row = remaining.remove(id);
            table.require(row!=null && row.peptideId()==peptide,"Broken or repeated evidence link "+id);
            parts.add(row.linked(),row.signal());
            if (policy.includes(row.linked())) signal.add(row.signal());
        }
        return signal;
    }

    static Map<String,Long> aggregate(Map<String,Path> inputs, String selection, Path output,
                                       List<String> warnings) throws IOException {
        return aggregate(inputs,selection,output,warnings,null);
    }

    static Map<String,Long> aggregate(Map<String,Path> inputs, String selection, Path output,
                                      List<String> warnings, Map<Integer,MaxQuantSpectra.Linked> spectra) throws IOException {
        return aggregate(inputs,selection,output,warnings,spectra,Policy.ALL);
    }

    static Map<String,Long> aggregate(Map<String,Path> inputs, String selection, Path output,
                                      List<String> warnings, Map<Integer,MaxQuantSpectra.Linked> spectra,
                                      Policy policy) throws IOException {
        if (policy==Policy.LINKED && !inputs.containsKey("evidence"))
            throw new IllegalArgumentException("Supply --evidence for linked-only measurement selection");
        if (spectra!=null && !inputs.containsKey("evidence"))
            throw new IllegalArgumentException("Supply --evidence when reconstructing MS/MS features");
        if (!Set.of("unique","razor").contains(selection))
            throw new IllegalArgumentException("Select --peptides-used unique or razor");
        var totals = new TreeMap<String,Long>();
        for (String key : List.of("peptides","groups","groups_with_signal","shared","nonunique_single_group",
                "assigned","selected","without_signal","selected_without_signal")) totals.put(key,0L);
        // The deposited unique flag is authoritative. Even one surviving group need not imply uniqueness.
        var peptides = new HashMap<Integer,Peptide>();
        boolean fromEvidence=inputs.containsKey("evidence");
        var types = new MaxQuantEvidence.Types();
        if (fromEvidence) {
            for (String key : List.of("evidence","evidence_without_msms","unlinked_with_signal",
                    "groups_with_unlinked_signal","groups_with_only_unlinked_signal")) totals.put(key,0L);
        }
        var remaining=fromEvidence ? evidence(inputs.get("evidence"),totals,spectra,types) : null;
        try (var t = new MaxQuantTable(inputs.get("peptides"));
             var export = Files.newBufferedWriter(output.resolve("peptides.tsv"))) {
            t.need("id","Unique (Groups)","Protein group IDs");
            if (fromEvidence) t.need("Evidence IDs");
            else t.reporters(NAMES);
            export.write("id\t"+String.join("\t",NAMES)+"\n");
            while (t.next()) {
                int id = t.id("id");
                Parts parts = fromEvidence ? new Parts() : null;
                var peptide = new Peptide(t,fromEvidence ? fromEvidence(t,remaining,id,policy,parts) : Signal.read(t),parts);
                export.write(Integer.toString(id));
                peptide.signal.write(export);
                t.require(peptides.putIfAbsent(id,peptide)==null,"Duplicate peptide id "+id);
                count(totals,"peptides");
                if (!peptide.unique) {
                    count(totals,"shared");
                    if (peptide.groups.size()==1) count(totals,"nonunique_single_group");
                }
                if (peptide.signal.empty()) count(totals,"without_signal");
            }
        }
        if (fromEvidence && !remaining.isEmpty()) throw new IOException("Evidence rows without peptide links");
        if (fromEvidence) {
            policy.warn(warnings,totals.get("unlinked_with_signal"));
            types.write(output,policy);
        }
        var groups = new HashSet<Integer>();
        try (var table = new MaxQuantTable(inputs.get("groups"));
             var result = Files.newBufferedWriter(output.resolve("protein-groups.tsv"));
             var audit = Files.newBufferedWriter(output.resolve("assignments.tsv"));
             var sources = fromEvidence ? Files.newBufferedWriter(output.resolve("group-evidence.tsv")) : null) {
            if (fromEvidence) MaxQuantEvidence.header(sources,"group_id");
            table.need("id","Protein IDs","Peptide IDs","Peptide is razor","Unique peptides","Razor + unique peptides");
            table.need(FLAGS);
            result.write("id\tProtein IDs\tReverse\tPotential contaminant\tOnly identified by site\tUnique peptides"+
                    "\tRazor + unique peptides\tSelected peptides\t"+String.join("\t",NAMES)+"\n");
            audit.write("group_id\tpeptide_id\tunique\trazor\tselected\thas_signal\n");
            while (table.next()) {
                int gid = table.id("id");
                table.require(groups.add(gid),"Duplicate group id "+gid);
                String proteins = table.token("Protein IDs");
                String[] flags = new String[FLAGS.length];
                for (int i=0;i<flags.length;i++) {
                    flags[i] = table.get(FLAGS[i]);
                    table.require(flags[i].isEmpty() || flags[i].equals("+"),"Invalid "+FLAGS[i]);
                }
                int[] refs = table.ids("Peptide IDs");
                String[] razor = table.get("Peptide is razor").split(";",-1);
                table.require(refs.length>0 && refs.length==razor.length,"Mismatched peptide links and razor flags");
                var sum = new Signal();
                Parts groupParts = fromEvidence ? new Parts() : null;
                int unique = 0, assigned = 0, selected = 0;
                for (int i=0;i<refs.length;i++) {
                    Peptide peptide = peptides.get(refs[i]);
                    table.require(peptide!=null && peptide.groups.remove(gid),"Missing reciprocal peptide link "+refs[i]);
                    table.require(razor[i].equals("True") || razor[i].equals("False"),"Expected True or False in Peptide is razor");
                    boolean owner = razor[i].equals("True");
                    table.require(!peptide.unique || owner,"Unique peptide marked as unassigned");
                    if (peptide.unique) unique++;
                    if (owner) {
                        table.require(!peptide.assigned,"Peptide assigned twice "+refs[i]);
                        peptide.assigned=true;
                        assigned++;
                        count(totals,"assigned");
                    }
                    boolean use = selection.equals("unique") ? peptide.unique : owner;
                    if (use) {
                        sum.add(peptide.signal);
                        if (fromEvidence) groupParts.add(peptide.parts);
                        selected++;
                        count(totals,"selected");
                        if (peptide.signal.empty()) count(totals,"selected_without_signal");
                    }
                    audit.write(gid+"\t"+refs[i]+"\t"+peptide.unique+"\t"+owner+"\t"+use+"\t"+!peptide.signal.empty()+"\n");
                }
                table.require(unique==table.id("Unique peptides") && assigned==table.id("Razor + unique peptides"),
                        "Reported unique or razor counts disagree with links");
                count(totals,"groups");
                if (!sum.empty()) count(totals,"groups_with_signal");
                result.write(gid+"\t"+proteins+"\t"+String.join("\t",flags)+"\t"+unique+"\t"+assigned+"\t"+selected);
                sum.write(result);
                if (fromEvidence) groupParts.write(sources,gid,policy,totals);
            }
        }
        for (var e : peptides.entrySet()) {
            Peptide peptide=e.getValue();
            if (!peptide.groups.isEmpty() || !peptide.assigned)
                throw new IOException("Missing group link or no razor owner for peptide "+e.getKey()+". Supply complete tables");
        }
        if (totals.get("nonunique_single_group")>0)
            warnings.add("WARNING. "+totals.get("nonunique_single_group")+" nonunique peptides link to one group. Preserved Unique (Groups).");
        return totals;
    }

    /** The standalone 2025 procedure takes a labeled response matrix, never a list of lot percentages. */
    static Map<String,Long> correct(Map<String,Path> inputs, Path output) throws IOException {
        String[] channels;
        MaxQuantCorrection solver;
        try (var matrix = new MaxQuantTable(inputs.get("matrix"))) {
            channels = matrix.channels("channel");
            int n = channels.length;
            matrix.require(n<=32,"At most 32 reporter channels");
            double[][] weights = new double[n][];
            for (int i=0;i<n;i++) {
                matrix.require(matrix.next() && channels[i].equals(matrix.token("channel")),
                        "Matrix rows and columns must have identical channel order");
                weights[i] = matrix.numbers(channels);
            }
            matrix.require(!matrix.next(),"Unexpected matrix rows");
            solver = new MaxQuantCorrection(weights);
        }
        Set<String> ids = new HashSet<>();
        long active = 0;
        try (var data = new MaxQuantTable(inputs.get("input"));
             var result = Files.newBufferedWriter(output.resolve("corrected.tsv"))) {
            data.require(Arrays.equals(channels,data.channels("id")),"Measurement and matrix channels differ");
            result.write("id\t"+String.join("\t",channels)+"\n");
            while (data.next()) {
                String id = data.token("id");
                data.require(ids.add(id),"Duplicate reporter measurement id");
                double[] observed = data.numbers(channels);
                double[] corrected = solver.correct(observed);
                result.write(id);
                boolean positive = false;
                for (double value : corrected) {
                    result.write("\t"+value);
                    positive |= value>0;
                }
                if (positive) active++;
                result.write("\n");
            }
        }
        return Map.of("measurements",(long)ids.size(),"with_signal",active);
    }
}
