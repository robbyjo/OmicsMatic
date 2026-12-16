/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.phylogeny.NewickTree;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.regex.Pattern;

final class TreeMixProducts {
    record Fit(int migrations,double likelihood) {}
    private static final Pattern TERMINAL=Pattern.compile("Exiting ln\\(likelihood\\) with (\\d+) migration events: (\\S+)");
    private TreeMixProducts() {}

    static Fit validate(Path dir,List<String> populations,boolean corrected) throws IOException {
        for (String name:List.of("fit.treeout.gz","fit.llik","fit.edges.gz","fit.vertices.gz","fit.cov.gz","fit.covse.gz","fit.modelcov.gz")) {
            if (!Files.isRegularFile(dir.resolve(name))) throw new IOException("Original TreeMix exited without "+name+". Inspect original.log");
        }
        var taxa=Set.copyOf(populations);
        for (String file:List.of("fit.cov.gz","fit.covse.gz","fit.modelcov.gz"))
            matrix(dir.resolve(file),taxa);
        var fit=likelihood(dir.resolve("fit.llik"));
        try (var reader=FollowupSupport.textReader(dir.resolve("fit.treeout.gz"))) {
            int trees=corrected?1:2;
            for (int i=0;i<trees;i++) {
                String line=reader.readLine();
                if (line==null || !NewickTree.parse(line.strip()).taxa().equals(taxa))
                    throw new IOException("Original tree tips differ from supplied populations");
            }
            int migrations=0;
            for (String line;(line=reader.readLine())!=null;) {
                String[] row=fields(line);
                if (row.length!=6) throw new IOException("Incomplete original migration row");
                finite(row[0],"migration weight");
                migrations++;
            }
            if (migrations!=fit.migrations()) throw new IOException("Original likelihood and tree disagree on the fitted migration count");
        }
        validateGraph(dir,taxa,fit.migrations(),corrected);
        return fit;
    }

    static Fit likelihood(Path file) throws IOException {
        if (!Files.isRegularFile(file)) throw new IOException("Missing original fit.llik; inspect original.log");
        var lines=Files.readAllLines(file);
        if (lines.size()!=2 || !lines.get(0).startsWith("Starting ln(likelihood) with "))
            throw new IOException("Incomplete original fit.llik; inspect original.log");
        var end=TERMINAL.matcher(lines.get(1).strip());
        if (!end.matches()) throw new IOException("Missing terminal likelihood and migration count in fit.llik");
        return new Fit(Integer.parseInt(end.group(1)),finite(end.group(2),"final likelihood"));
    }

    static void matrix(Path path,Set<String> taxa) throws IOException {
        try (var input=FollowupSupport.textReader(path)) {
            String header=input.readLine(); if (header==null) throw new IOException("Empty original "+path.getFileName());
            var columns=Arrays.asList(fields(header));
            if (columns.size()!=taxa.size() || !new HashSet<>(columns).equals(taxa))
                throw new IOException("Population columns do not match the input in "+path.getFileName());
            var seen=new HashSet<String>();
            for (String line;(line=input.readLine())!=null;) {
                var row=fields(line);
                if (row.length!=columns.size()+1 || !taxa.contains(row[0]) || !seen.add(row[0]))
                    throw new IOException("Invalid population row in "+path.getFileName());
                for(int i=1;i<row.length;i++) finite(row[i],path.getFileName().toString());
            }
            if (!seen.equals(taxa)) throw new IOException("Missing populations in "+path.getFileName());
        }
    }

    private static void validateGraph(Path dir,Set<String> taxa,int migrations,boolean corrected) throws IOException {
        var vertices=new HashSet<String>(); var tips=new HashSet<String>(); int roots=0;
        try (var input=FollowupSupport.textReader(dir.resolve("fit.vertices.gz"))) {
            for (String line;(line=input.readLine())!=null;) {
                var r=fields(line);
                if (r.length<5 || !vertices.add(r[0])) throw new IOException("Malformed or duplicate original graph vertex");
                if (r[2].equals("ROOT")) roots++;
                if (r[4].equals("TIP") && !tips.add(r[1])) throw new IOException("Duplicate original graph tip");
            }
        }
        if (roots!=1 || !tips.equals(taxa)) throw new IOException("Original graph vertices lack one root or the exact input tips");
        int edgeCount=0, migrationEdges=0;
        try (var input=FollowupSupport.textReader(dir.resolve("fit.edges.gz"))) {
            for (String line;(line=input.readLine())!=null;) {
                var r=fields(line);
                if (r.length!=(corrected?7:6) || !vertices.contains(r[0]) || !vertices.contains(r[1]))
                    throw new IOException("Original graph edge is incomplete or references an absent vertex");
                finite(r[2],"edge length"); finite(r[3],"edge weight");
                if (r[4].equals("MIG")) migrationEdges++;
                else if (!r[4].equals("NOT_MIG")) throw new IOException("Unknown original graph edge role");
                edgeCount++;
            }
        }
        if (migrationEdges!=migrations || edgeCount!=vertices.size()-1+migrations)
            throw new IOException("Original vertex/edge and likelihood counts disagree");
    }
    private static String[] fields(String line) { return line.strip().split("\\s+"); }
    private static double finite(String s,String role) throws IOException {
        try {
            double n=Double.parseDouble(s);
            if (Double.isFinite(n)) return n;
        } catch (NumberFormatException ignored) { /* report the source output and the remedy below */ }
        throw new IOException("Nonfinite or malformed "+role+" in original output ("+s+"). Check population overlap, counts and complete blocks");
    }
}
