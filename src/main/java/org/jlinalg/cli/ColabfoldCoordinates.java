/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.GsonBuilder;
import jdistlib.accelerator.CpuComputeBackend;
import org.jlinalg.protein.MolecularGeometry;
import org.jlinalg.protein.ProteinStructure;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Measurements on C-alpha atoms in predicted or experimental coordinate files. */
final class ColabfoldCoordinates {
    private ColabfoldCoordinates() { }

    private record Key(String chain, int number, String insertion) { }
    private record Pair(String id, Key first, Key second, boolean fit) { }
    private record Match(Pair pair, ProteinStructure.Residue first, ProteinStructure.Residue second) {
        boolean present() { return first != null && second != null; }
        String status() {
            if (first == null) return second == null ? "MISSING_BOTH" : "MISSING_FIRST";
            return second == null ? "MISSING_SECOND" : "OK";
        }
    }

    static Map<String,Object> run(String operation, Map<String,String> opts, Path out) throws IOException {
        boolean compare = operation.equals("compare-structures");
        int modelNumber = FollowupSupport.integer(opts, "model-number", 1, 1, Integer.MAX_VALUE);
        var first = coordinates(ColabfoldCli.file(opts,"model"), modelNumber);
        var second = compare ? coordinates(ColabfoldCli.file(opts,"reference"),
                FollowupSupport.integer(opts,"reference-model-number",1,1,Integer.MAX_VALUE)) : first;
        boolean ranges = opts.containsKey("ranges");
        if (ranges == opts.containsKey("pairs")) throw new IOException("Supply either --pairs or --ranges");
        var pairs = readPairs(ColabfoldCli.file(opts,ranges ? "ranges" : "pairs"),ranges,compare);
        var matches = new ArrayList<Match>();
        for (Pair pair : pairs) matches.add(new Match(pair,first.get(pair.first()),second.get(pair.second())));
        int present = (int)matches.stream().filter(Match::present).count();
        var warnings = new ArrayList<String>();
        if (present < matches.size()) warnings.add((matches.size()-present)
                + " requested pairs lack coordinates. Inspect the MISSING rows and check the chain, author numbering and insertion codes.");
        var report = new LinkedHashMap<String,Object>();
        report.put("pairs_requested",matches.size()); report.put("both_coordinates_present",present);
        if (compare) compare(matches,out,report);
        else writeRows(out.resolve("distances.tsv"),matches,null);
        report.put("units","angstrom"); report.put("warnings",warnings);
        return report;
    }

    private static Map<Key,ProteinStructure.Residue> coordinates(Path path, int number) throws IOException {
        String name=path.getFileName().toString().toLowerCase(Locale.ROOT);
        if (name.endsWith(".gz")) name=name.substring(0,name.length()-3);
        String format=name.endsWith(".pdb") || name.endsWith(".ent") ? "pdb"
                : name.endsWith(".cif") || name.endsWith(".mmcif") ? "cif" : "";
        if (format.isEmpty()) throw new IOException("Use PDB or mmCIF coordinates, optionally gzip-compressed: "+path);
        var data=new StringWriter();
        try (var reader=FollowupSupport.textReader(path)) { reader.transferTo(data); }
        var model=ProteinStructure.parse(data.toString(),format,number,false,1_000_000);
        var result=new LinkedHashMap<Key,ProteinStructure.Residue>();
        for (var r:model.residues()) {
            var key=new Key(r.chain(),r.authorNumber(),r.insertion());
            if (result.putIfAbsent(key,r)!=null) throw new IOException("Ambiguous coordinate "+key+" in "+path);
        }
        if (result.isEmpty()) throw new IOException("No C-alpha coordinates for model "+number+" in "+path);
        return result;
    }

    private static List<Pair> readPairs(Path file, boolean ranges, boolean compare) throws IOException {
        var result=new ArrayList<Pair>();
        try (var reader=FollowupSupport.textReader(file)) {
            String line=reader.readLine();
            if (line==null) throw new IOException("Empty residue correspondence file");
            var headers=Arrays.asList(line.replaceFirst("^\\uFEFF","").split("\\t",-1));
            var unique=new HashSet<>(headers);
            List<String> required=ranges ? List.of("chain1","start1","chain2","start2","length")
                    : List.of("chain1","residue1","chain2","residue2");
            if (headers.size()!=unique.size() || !unique.containsAll(required))
                throw new IOException("Expected unique TSV columns including "+required);
            if (!compare && unique.contains("use_for_fit")) throw new IOException("use_for_fit applies to compare-structures");
            int row=1;
            while ((line=reader.readLine())!=null) {
                row++;
                if(line.isBlank()) continue;
                var values=line.split("\\t",-1);
                if(values.length!=headers.size()) throw new IOException("Wrong field count in "+file+" line "+row);
                var r=new HashMap<String,String>();
                for(int i=0;i<headers.size();i++) r.put(headers.get(i),values[i]);
                try {
                    int n=ranges ? Integer.parseInt(r.get("length")) : 1;
                    if(n<1 || (long)result.size()+n>1_000_000) throw new IllegalArgumentException("Require 1 to 1000000 total residue pairs");
                    String id=r.getOrDefault("id",Integer.toString(row-1));
                    String ins1=blank(r.get("insertion1")), ins2=blank(r.get("insertion2"));
                    if (ranges && (!ins1.isEmpty() || !ins2.isEmpty())) throw new IllegalArgumentException("List insertion-coded coordinates with --pairs");
                    int start1=Integer.parseInt(r.get(ranges?"start1":"residue1")),start2=Integer.parseInt(r.get(ranges?"start2":"residue2"));
                    boolean fit=switch (r.getOrDefault("use_for_fit","1")) {
                        case "1","true" -> true; case "0","false" -> false;
                        default -> throw new IllegalArgumentException("use_for_fit must be 1 or 0");
                    };
                    for(int k=0;k<n;k++) {
                        var a=new Key(blank(r.get("chain1")),Math.addExact(start1,k),ins1);
                        var b=new Key(blank(r.get("chain2")),Math.addExact(start2,k),ins2);
                        result.add(new Pair(ranges?id+":"+(k+1):id,a,b,fit));
                    }
                } catch (RuntimeException e) { throw new IOException(file+" line "+row+". "+e.getMessage(),e); }
            }
        }
        if(result.isEmpty()) throw new IOException("No requested residue pairs");
        return result;
    }

    private static String blank(String value) { return value==null || value.equals(".") ? "" : value; }
    private static MolecularGeometry.Point point(ProteinStructure.Residue r) { return new MolecularGeometry.Point(r.x(),r.y(),r.z()); }

    private static void compare(List<Match> matches, Path out, Map<String,Object> report) throws IOException {
        var mobile=new ArrayList<MolecularGeometry.Point>(); var target=new ArrayList<MolecularGeometry.Point>();
        var seen1=new HashSet<Key>(); var seen2=new HashSet<Key>();
        for (Match m:matches) if (m.present() && m.pair().fit()) {
            if (!seen1.add(m.pair().first()) || !seen2.add(m.pair().second()))
                throw new IOException("Fitted residue correspondence must be one-to-one. Duplicate at "+m.pair().id());
            mobile.add(point(m.first())); target.add(point(m.second()));
        }
        if(mobile.size()<3) throw new IOException("Supply at least three mapped fitting pairs with C-alpha coordinates");
        var fit=MolecularGeometry.fit(mobile,target,MolecularGeometry.Degeneracy.ERROR,new CpuComputeBackend());
        int n=0; double sum=0;
        for (Match m:matches) if(m.present() && !m.pair().fit()) {
            double distance=MolecularGeometry.distance(fit.apply(point(m.first())),point(m.second()));
            sum+=distance*distance;n++;
        }
        String heldout=n==0 ? "NA" : Double.toString(Math.sqrt(sum/n));
        FollowupSupport.table(out.resolve("fit.tsv"),
                List.of("fitted_pairs","initial_rmsd_angstrom","fitted_rmsd_angstrom","max_fitted_residual_angstrom","evaluation_pairs","evaluation_rmsd_angstrom"),
                Collections.singletonList(new String[]{Integer.toString(fit.pairs()),Double.toString(fit.initialRmsd()),Double.toString(fit.rmsd()),
                        Double.toString(fit.maximumResidual()),Integer.toString(n),heldout}));
        var transform=Map.of("rotation",fit.rotation(),"translation",fit.translation(),"convention","reference = rotation * mobile + translation");
        Files.writeString(out.resolve("transform.json"),new GsonBuilder().setPrettyPrinting().create().toJson(transform)+"\n");
        writeRows(out.resolve("residuals.tsv"),matches,fit);
        report.put("fitted_pairs",fit.pairs());report.put("evaluation_pairs",n);
    }

    private static void writeRows(Path path,List<Match> matches,MolecularGeometry.Fit fit) throws IOException {
        try(var writer=Files.newBufferedWriter(path)) {
            writer.write("id\tchain1\tresidue1\tinsertion1\tamino1\tchain2\tresidue2\tinsertion2\tamino2\tstatus\t");
            writer.write(fit==null?"distance_angstrom\n":"use_for_fit\tinitial_distance_angstrom\tresidual_angstrom\n");
            for(Match m:matches) {
                Key a=m.pair().first(), b=m.pair().second();
                var cells=new ArrayList<>(List.of(m.pair().id(),a.chain(),Integer.toString(a.number()),a.insertion(),
                        m.first()==null?"NA":String.valueOf(m.first().aminoAcid()),b.chain(),Integer.toString(b.number()),b.insertion(),
                        m.second()==null?"NA":String.valueOf(m.second().aminoAcid()),m.status()));
                if(fit!=null) cells.add(m.pair().fit()?"1":"0");
                cells.add(m.present()?Double.toString(MolecularGeometry.distance(point(m.first()),point(m.second()))):"NA");
                if(fit!=null) cells.add(m.present()?Double.toString(MolecularGeometry.distance(fit.apply(point(m.first())),point(m.second()))):"NA");
                FollowupSupport.row(writer,cells.toArray(String[]::new));
            }
        }
    }
}
