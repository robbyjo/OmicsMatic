/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;
import java.util.zip.GZIPInputStream;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.formula.*;
import org.jlinalg.model.MissingDataPolicy;

/** Complete cases, factor contrasts and original observation indices for a single grouping factor. */
record Lme4Data(double[] y, double[][] x, double[] weight, double[] offset, List<String> groups,
                List<String> terms, String grouping, int[] rowNumbers, int inputRows,
                double saturatedEffective, double saturatedOriginal) {
    private static final String ID = "[A-Za-z.][A-Za-z0-9._]*";
    private static final Pattern RANDOM = Pattern.compile("\\(1\\|("+ID+")\\)");
    private static final Pattern COUNTS = Pattern.compile("cbind\\(("+ID+"),("+ID+")(-("+ID+"))?\\)");
    private static final Pattern PREDICTOR = Pattern.compile(ID+"(?:[*:]" + ID + ")*");
    private static final Pattern OFFSET = Pattern.compile("offset\\(("+ID+")\\)");

    static Lme4Data read(Path path, String formula, String family, String weightName) throws IOException {
        String[] sides=formula.replaceAll("\\s+","").split("~",-1);
        if(sides.length!=2) throw new IOException("Supply response ~ fixed terms + (1 | grouping)");
        Set<String> required=new LinkedHashSet<>(), predictors=new LinkedHashSet<>();
        List<String> fixed=new ArrayList<>();
        String grouping=null;
        for(String term:sides[1].split("\\+",-1)){
            Matcher random=RANDOM.matcher(term),offset=OFFSET.matcher(term);
            if(random.matches()){
                if(grouping!=null) throw new IOException("Native fit supports one random intercept. Use fit-original for multiple random terms.");
                grouping=random.group(1);required.add(grouping);
            } else {
                if(offset.matches()) predictors.add(offset.group(1));
                else if(PREDICTOR.matcher(term).matches()) predictors.addAll(Arrays.asList(term.split("[*:]",-1)));
                else if(!term.equals("1")) throw new IOException("Native fit requires an intercept, named predictors, interactions or an offset. Prepare transformed columns or use fit-original for "+term);
                fixed.add(term);
            }
        }
        if(grouping==null) throw new IOException("Specify one random intercept, (1 | group), or use fit-original.");
        if(fixed.isEmpty()) fixed.add("1");
        required.addAll(predictors);
        Matcher counts=COUNTS.matcher(sides[0]);
        boolean grouped=counts.matches();
        if(grouped){
            if(!family.equals("binomial")) throw new IOException("Two-column outcomes require a binomial model");
            required.add(counts.group(1));required.add(counts.group(2));
            if(counts.group(4)!=null) required.add(counts.group(4));
        } else {
            if(!sides[0].matches(ID)) throw new IOException("Supply a numeric response column or cbind(success,failure)");
            required.add(sides[0]);
        }
        if(weightName!=null) required.add(weightName);
        List<Map<String,String>> rows=new ArrayList<>();
        List<Integer> indices=new ArrayList<>();
        int total=0;
        var format=CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).setIgnoreEmptyLines(true).get();
        try(var stream=Files.newInputStream(path);
            var reader=new InputStreamReader(path.getFileName().toString().endsWith(".gz") ? new GZIPInputStream(stream) : stream,StandardCharsets.UTF_8);
            var csv=format.parse(reader)){
            if(new HashSet<>(csv.getHeaderNames()).size()!=csv.getHeaderNames().size()) throw new IOException("Duplicate input column names");
            for(String name:required) if(!csv.getHeaderNames().contains(name)) throw new IOException("Missing model column "+name);
            for(var record:csv){
                total++;
                if(!record.isConsistent()) throw new IOException("Wrong number of fields in data row "+total);
                Map<String,String> row=new HashMap<>();
                for(String name:required) {
                    String value=record.get(name);
                    if(!value.isEmpty() && !value.equals("NA") && !value.equals("NaN")) row.put(name,value);
                }
                if(row.size()==required.size()){rows.add(row);indices.add(total);}
            }
        }
        if(rows.isEmpty()) throw new IOException("No complete model observations");
        int n=rows.size();
        var builder=ModelTable.builder(n);
        for(String name:predictors) {
            String[] values=rows.stream().map(r->r.get(name)).toArray(String[]::new);
            double[] numeric=new double[n];
            boolean categorical=false;
            for(int i=0;i<n;i++){
                try {numeric[i]=Double.parseDouble(values[i]);}
                catch(NumberFormatException e){categorical=true;break;}
                if(!Double.isFinite(numeric[i])) throw new IOException("Nonfinite value in "+name);
            }
            if(categorical) builder.categorical(name,values); else builder.numeric(name,numeric);
        }
        double[] y=new double[n],weights=new double[n];
        List<String> groups=new ArrayList<>(n);
        double saturatedEffective=0, saturatedGrouped=0;
        boolean multiTrialResponse=false;
        for(int i=0;i<n;i++){
            Map<String,String> row=rows.get(i);
            groups.add(row.get(grouping));
            weights[i]=weightName==null ? 1 : number(row.get(weightName),weightName);
            if(!(weights[i]>0)) throw new IOException("Native fit requires positive observed weights. Use fit-original for zero-weight rows.");
            if(grouped){
                double success=number(row.get(counts.group(1)),counts.group(1));
                double failure=number(row.get(counts.group(2)),counts.group(2));
                if(counts.group(4)!=null) failure-=number(row.get(counts.group(4)),counts.group(4));
                if(success<0 || failure<0 || success+failure<=0 || success!=Math.rint(success) || failure!=Math.rint(failure))
                    throw new IOException("Grouped binomial counts must be nonnegative integers with a positive total");
                double trials=success+failure;
                y[i]=success/trials;
                saturatedGrouped+=weights[i]*jdistlib.Binomial.density(success,trials,y[i],true);
                if(trials>1) multiTrialResponse=true;
                weights[i]*=trials;
            } else {
                String value=row.get(sides[0]);
                if(family.equals("binomial") && Set.of("TRUE","FALSE").contains(value)) y[i]=value.equals("TRUE")?1:0;
                else y[i]=number(value,sides[0]);
            }
            if(family.equals("binomial"))
                saturatedEffective+=jdistlib.Binomial.density(Math.rint(y[i]*weights[i]),weights[i],y[i],true);
        }
        if(new HashSet<>(groups).size()<2) throw new IOException("The grouping factor must have at least two observed levels");
        String response="lme4FitResponse";
        while(required.contains(response)) response+="X";
        builder.numeric(response,y);
        var design=Formula.compile(response+" ~ "+String.join("+",fixed),builder.build(),FormulaOptions.defaults(),
                MissingDataPolicy.ERROR,Comparator.naturalOrder());
        double[][] x=new double[n][design.columns()];
        double[] flat=design.design();
        for(int i=0;i<n;i++) System.arraycopy(flat,i*x[i].length,x[i],0,x[i].length);
        if(n<=x[0].length) throw new IOException("More complete observations than fixed-effect coefficients are required");
        double[] offset=design.offset();
        return new Lme4Data(y,x,weights,offset==null ? new double[n] : offset,groups,design.coefficientNames(),grouping,
                indices.stream().mapToInt(Integer::intValue).toArray(),total,saturatedEffective,
                multiTrialResponse ? saturatedGrouped : saturatedEffective);
    }

    private static double number(String value,String name) throws IOException {
        try {
            double v=Double.parseDouble(value);
            if(Double.isFinite(v)) return v;
        } catch(NumberFormatException ignored) {}
        throw new IOException("Expected finite numeric "+name+"; found "+value);
    }
}
