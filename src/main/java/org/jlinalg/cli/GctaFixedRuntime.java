/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.GctaFixedContrast.*;

/** R023 upstream route. Keep separate from the older general workflow profile. */
final class GctaFixedRuntime {
    private GctaFixedRuntime() {}
    private static final String SHA="0e14938080cc1353d6c5391819a4f9782737892c69e40c4beb67829e044344b3";

    static GctaFixedModel fit(Inputs inputs,Path pheno,Path dir,List<String> warnings) throws Exception {
        if (!inputs.options.containsKey("gcta"))
            throw new VariantScoreAnalysis.Unavailable("Supply the tested GCTA 1.95.1 Windows binary with --gcta where permitted");
        Path executable=inputs.use("gcta");
        if (!FollowupSupport.hash(executable).equals(SHA))
            throw new VariantScoreAnalysis.Unavailable("Executable differs from the verified GCTA 1.95.1 Windows build. "
                    + "Use the documented binary or import a completed log");
        Path list=inputs.use("mgrm"), q=inputs.use("qcovar"), c=inputs.use("covar"), terms=inputs.use("terms");
        var prefixes=new LinkedHashSet<String>();
        for (String line:Files.readAllLines(list)) {
            Path prefix=list.getParent().resolve(line).normalize();
            if (line.isBlank() || prefix.toString().chars().anyMatch(Character::isWhitespace)
                    || !prefixes.add(prefix.toString()))
                throw new IOException("Use distinct GRM prefixes without spaces, one per line");
            for (String suffix:List.of(".grm.bin",".grm.N.bin",".grm.id"))
                inputs.remember("matrix_"+prefixes.size()+suffix,Pin.read(Path.of(prefix+suffix)));
        }
        if (prefixes.size()<2) throw new IOException("The multiple-GRM route requires two or more matrices");
        Files.write(dir.resolve("mgrm.txt"),prefixes);
        var command=List.of(executable.toString(),"--mgrm","mgrm.txt","--pheno",pheno.toString(),
                "--qcovar",q.toString(),"--covar",c.toString(),"--reml","--reml-est-fix-varcov",
                "--reml-no-constrain","--thread-num","1","--out","result");
        int seconds=FollowupSupport.integer(inputs.options,"timeout",3600,1,604800);
        inputs.meta.put("command",command);
        Path console=dir.resolve("gcta-output.txt");
        int code=process(command,console,dir,seconds);
        inputs.meta.put("process_exit",code);
        if (code!=0) throw new IOException("GCTA exited "+code+". "+diagnostic(console));
        return read(dir.resolve("result.log"),dir.resolve("result.hsq"),terms,inputs.meta,warnings);
    }

    private static int unique(List<String> lines,String prefix) throws IOException {
        int pos=-1;
        for (int i=0;i<lines.size();i++) if (lines.get(i).startsWith(prefix)) {
            if (pos>=0) throw new IOException("Repeated GCTA block "+prefix);
            pos=i;
        }
        if (pos<0) throw new IOException("Missing GCTA block "+prefix+". Check convergence and --reml-est-fix-varcov");
        return pos;
    }

    private static String[] row(List<String> lines,int i,int n) throws IOException {
        if (i>=lines.size()) throw new IOException("Truncated GCTA result");
        String[] fields=lines.get(i).split("\\s+");
        if (fields.length!=n) throw new IOException("GCTA field count mismatch near "+lines.get(i));
        return fields;
    }

    private static List<String> lines(Path file) throws IOException {
        if (Files.size(file)>64L*1024*1024) throw new IOException("Supply a single GCTA report under 64 MiB");
        try (var s=Files.lines(file)) { return s.map(String::strip).filter(x->!x.isEmpty()).toList(); }
    }

    static GctaFixedModel read(Path log,Path summary,Path mapping,Map<String,Object> meta,List<String> warnings)
            throws IOException {
        var names=new ArrayList<String>();
        var selected=new ArrayList<Integer>();
        try (var t=open(mapping,"source","term")) {
            boolean subset=t.getHeaderNames().contains("include");
            requireColumns(t,subset ? Set.of("source","term","include") : Set.of("source","term"));
            for (var r:t) {
                String expected=names.isEmpty() ? "mean" : "X_"+(names.size()+1);
                if (!expected.equals(label(r,"source"))) throw new IOException("Expected "+expected+" in the original coefficient order");
                if (!subset || "1".equals(field(r,"include"))) selected.add(names.size());
                else if (!"0".equals(field(r,"include"))) throw new IOException("Use 0 or 1 in include");
                names.add(label(r,"term"));
            }
        }
        int n=names.size();
        if (n<2 || n>GctaFixedModel.MAX_TERMS)
            throw new IOException("Use 2 to 512 mapped fixed effects, including the intercept");
        if (new HashSet<>(names).size()!=n || selected.isEmpty())
            throw new IOException("Supply unique names and include at least one coefficient");
        var l=lines(log);
        var h=lines(summary);
        String version=l.get(unique(l,"* version "));
        if (!version.matches("\\* version v?1\\.(94\\.3|95\\.1)(\\s+.*)?"))
            throw new IOException("Expected a GCTA 1.94.3 or 1.95.1 fixed covariance log");
        meta.put("gcta_version",version);
        int convergence=unique(l,"Log-likelihood ratio converged.");
        int fx=unique(l,"Estimates of fixed effects:");
        int vc=unique(l,"Variance-covariance matrix of the estimated fixed effects:");
        int finish=unique(l,"Analysis finished at ");
        if (!l.contains("--reml-est-fix-varcov") || convergence>=fx || vc!=fx+n+2 || finish<=vc+n
                || unique(l,"Summary result of REML analysis has been saved")!=vc+n+1
                || l.stream().anyMatch(s->s.startsWith("Error:") || s.startsWith("An error occurs")))
            throw new IOException("Check GCTA options, completion and fixed-effect block sizes");
        if (!Arrays.equals(row(l,fx+1,3),new String[]{"Source","Estimate","SE"}))
            throw new IOException("Missing fixed-effect header");
        int hs=unique(h,"Fix_eff");
        if (!Arrays.equals(row(h,hs,2),new String[]{"Fix_eff","SE"}) || h.size()!=hs+n+1)
            throw new IOException("Check the matching .hsq file");
        double[] beta=new double[n],se=new double[n];
        double[][] covariance=new double[n][n];
        for (int i=0;i<n;i++) {
            var r=row(l,fx+2+i,3);
            var s=row(h,hs+1+i,2);
            if (!r[0].equals(i==0 ? "mean" : "X_"+(i+1))) throw new IOException("Invalid coefficient order");
            beta[i]=number(r[1],"estimate"); se[i]=number(r[2],"standard error");
            if (number(s[0],"Fix_eff")!=beta[i] || number(s[1],"SE")!=se[i])
                throw new IOException("Different log and .hsq estimates or SEs");
            String[] raw=row(l,vc+i+1,n);
            for (int j=0;j<n;j++) covariance[i][j]=number(raw[j],"fixed covariance");
            // Both the variance and the SE are printed to six decimal places.
            double lo=Math.max(0,se[i]-5e-7),hi=se[i]+5e-7;
            if (se[i]<0 || covariance[i][i]<0 || covariance[i][i]+5e-7<lo*lo || covariance[i][i]-5e-7>hi*hi)
                throw new IOException("Inconsistent rounded covariance diagonal at "+names.get(i));
        }
        warnings.add("Verify the term map against the original quantitative and categorical design. "
                + "GCTA rounds estimates, SEs and the covariance separately. Contrasts use the matrix. "
                + "Family predictions use the printed SEs and off-diagonal covariance. Review precision when effects cancel.");
        if (l.contains("--reml-no-constrain"))
            warnings.add("Unconstrained REML. Check all component estimates, including possible negative values, in the .hsq file.");
        for (String s:l) if (s.startsWith("Warning:")) warnings.add(s);
        if (selected.size()==n) return new GctaFixedModel(names,beta,se,covariance);
        warnings.add("Explicit term subset. All source positions and estimates were checked. "
                + "Positive definiteness is required only for the retained covariance block. "
                + "No rounded diagonal was replaced. See the recorded excluded terms.");
        meta.put("excluded_terms",java.util.stream.IntStream.range(0,n)
                .filter(i->!selected.contains(i)).mapToObj(names::get).toList());
        return new GctaFixedModel(selected.stream().map(names::get).toList(),
                selected.stream().mapToDouble(i->beta[i]).toArray(),
                selected.stream().mapToDouble(i->se[i]).toArray(),
                selected.stream().map(i->selected.stream().mapToDouble(j->covariance[i][j]).toArray()).toArray(double[][]::new));
    }
}
