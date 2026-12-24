/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;

/** Validate a complete Vina 1.1.2 result against both the input ligand and the runtime log. */
final class VinaResults {
    private VinaResults() {}
    private static final String RESULT = "REMARK VINA RESULT:";

    private static void require(boolean ok, String message) throws IOException {
        if (!ok) throw new IOException(message);
    }

    private static double number(String s) throws IOException {
        require(s.matches("-?[0-9]+(?:\\.[0-9]+)?"),"Invalid Vina numeric field");
        double value=Double.parseDouble(s);
        require(Double.isFinite(value),"Nonfinite Vina result");
        return value;
    }

    private static List<String> lines(Path file) throws IOException {
        require(Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS) && Files.size(file)<=1_000_000,
                "Missing or oversized Vina file " + file.getFileName());
        return Files.readAllLines(file);
    }

    private static void sameRecord(String source, String actual, int mode) throws IOException {
        if (!source.startsWith("ATOM  ")) {
            require(actual.equals(source),"Changed ligand record in mode " + mode);
            return;
        }
        require(source.length()>=54 && actual.length()==source.length()
                && actual.startsWith(source.substring(0,30)) && actual.substring(54).equals(source.substring(54)),
                "Changed ligand atom in mode " + mode);
        for (int start=30; start<54; start+=8)
            number(actual.substring(start,start+8).strip());
    }

    static int write(Path dir) throws IOException {
        var ligand = lines(dir.resolve(VinaCli.LIGAND));
        var log = lines(dir.resolve("vina.log"));
        var models = lines(dir.resolve("poses.pdbqt"));
        require(!ligand.isEmpty(),"Empty ligand");
        require(log.contains("Using random seed: 39695235") && log.contains("Refining results ... done.")
                && log.get(log.size()-1).equals("Writing output ... done."),"Incomplete or unexpected Vina log");
        int first=log.indexOf("-----+------------+----------+----------")+1;
        int n=log.size()-first-1;
        require(first>0 && n>=1 && n<=9 && models.size()==(ligand.size()+3)*n,
                "Inconsistent mode count or truncated Vina output");
        int offset=0;
        double previous=Double.NEGATIVE_INFINITY;
        var report = new StringBuilder("mode\tscore_kcal_mol\trmsd_lower_A\trmsd_upper_A\n");
        for (int i=1; i<=n; i++) {
            String[] values=log.get(first+i-1).strip().split("\\s+");
            require(values.length==4 && values[0].equals(Integer.toString(i)) &&
                    models.get(offset++).equals("MODEL "+i),"Missing, duplicate or unordered mode " + i);
            String result=models.get(offset++);
            require(result.startsWith(RESULT),"Missing Vina result for mode " + i);
            String[] fields=result.substring(RESULT.length()).strip().split("\\s+");
            require(fields.length==3,"Invalid Vina result width");
            for (int j=0; j<fields.length; j++)
                require(number(fields[j])==number(values[j+1]),"Log and model disagree for mode " + i);
            double score=number(fields[0]), lower=number(fields[1]), upper=number(fields[2]);
            require(score>=previous,"Modes out of score order");
            require(lower>=0 && lower<=upper && (i!=1 || upper==0),"Invalid RMSD interval for mode " + i);
            previous=score;
            for (String record : ligand) sameRecord(record,models.get(offset++),i);
            require(models.get(offset++).equals("ENDMDL"),"Missing ENDMDL for mode " + i);
            report.append(String.join("\t",values)).append('\n');
        }
        Files.writeString(dir.resolve("poses.tsv"),report,StandardOpenOption.CREATE_NEW);
        return n;
    }
}
