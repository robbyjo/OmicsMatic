/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** ggplot2/scales diverging colour mapping in CIELAB, for ggraph's edge colour scale. */
final class GgraphGradient {
    private GgraphGradient() {}
    static final String HELP = """
        ggraph gradient --table TSV --column NAME [--min X --max X] [--midpoint 0]
            [--low '#004488'] [--mid '#FFFFFF'] [--high '#994455'] [--na-colour white] --out NEW
        """;
    static final Set<String> OPTIONS = Set.of("table","column","min","max","midpoint","low","mid","high","na-colour");
    private static final double WHITE_X = 95.042854537718071, WHITE_Z = 108.890037079812814;

    static boolean zeroRange(double lo, double hi) {
        if (lo==hi) return true;
        double scale=Math.min(Math.abs(lo),Math.abs(hi));
        return scale!=0 && Math.abs((lo-hi)/scale)<1000*Math.ulp(1.0);
    }

    static double value(String token) {
        return switch (token) {
            case "", "NA", "\\N", "NaN" -> Double.NaN;
            case "Inf", "+Inf" -> Double.POSITIVE_INFINITY;
            case "-Inf" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(token);
        };
    }

    private record Lab(double l, double a, double b) {
        static Lab from(String color) {
            String rgb = switch (color.toLowerCase(Locale.ROOT)) {
                case "white" -> "#FFFFFF";
                case "black" -> "#000000";
                default -> color;
            };
            if (!rgb.matches("#[a-fA-F0-9]{6}")) throw new IllegalArgumentException("Use #RRGGBB, white or black for a colour stop: " + color);
            int bits=Integer.parseInt(rgb.substring(1),16);
            double r=linear(bits>>16), g=linear((bits>>8)&255), b=linear(bits&255);
            double x = curve((r*.4124564+g*.3575761+b*.1804375)/WHITE_X);
            double y = curve((r*.2126729+g*.7151522+b*.0721750)/100);
            double z = curve((r*.0193339+g*.1191920+b*.9503041)/WHITE_Z);
            return new Lab(116*y-16,500*(x-y),200*(y-z));
        }
        private static double linear(int channel) {
            double v=channel/255.0;
            return 100*(v>.04045 ? Math.pow((v+.055)/1.055,2.4) : v/12.92);
        }
        private static double curve(double t) { return t>.008856 ? Math.cbrt(t) : 7.787*t+16.0/116; }
        private static double inverse(double t) {
            double cube=t*t*t;
            return cube>.008856 ? cube : (t-16.0/116)/7.787;
        }
        private static int channel(double t) {
            double v= t>.0031308 ? 1.055*Math.pow(t,1/2.4)-.055 : 12.92*t;
            return (int)Math.round(255*Math.max(0,Math.min(1,v)));
        }
        String interpolate(Lab other,double fraction) {
            double light=l+(other.l-l)*fraction, ca=a+(other.a-a)*fraction, cb=b+(other.b-b)*fraction;
            double y=(light+16)/116;
            double x=inverse(y+ca/500)*WHITE_X/100, z=inverse(y-cb/200)*WHITE_Z/100;
            y=inverse(y);
            int r=channel(3.2404542*x-1.5371385*y-.4985314*z);
            int g=channel(-.9692660*x+1.8760108*y+.0415560*z);
            int b=channel(.0556434*x-.2040259*y+1.0572252*z);
            return "#"+HexFormat.of().withUpperCase().toHexDigits((byte)r)
                +HexFormat.of().withUpperCase().toHexDigits((byte)g)+HexFormat.of().withUpperCase().toHexDigits((byte)b);
        }
    }

    static Map<String,Object> run(Map<String,String> opts, Path products) throws IOException {
        Path file=GgraphCli.file(opts,"table");
        String column=FollowupSupport.required(opts,"column");
        boolean fixed=opts.containsKey("min");
        if (fixed!=opts.containsKey("max")) throw new IllegalArgumentException("Supply both --min and --max or omit both to train on finite values");
        double min, max;
        if (fixed) {
            min=FollowupSupport.number(opts,"min",0); max=FollowupSupport.number(opts,"max",0);
            if (max<min) throw new IllegalArgumentException("--max is smaller than --min");
        } else {
            min=Double.POSITIVE_INFINITY; max=Double.NEGATIVE_INFINITY;
            try (var table=new GwasE2gTsv(file,column)) {
                while (table.next()) {
                    double x=value(table.get(column));
                    if (Double.isFinite(x)) { min=Math.min(min,x); max=Math.max(max,x); }
                }
            }
        }
        double midpoint=FollowupSupport.number(opts,"midpoint",0);
        var low=Lab.from(opts.getOrDefault("low","#004488"));
        var mid=Lab.from(opts.getOrDefault("mid","#FFFFFF"));
        var high=Lab.from(opts.getOrDefault("high","#994455"));
        String na=opts.getOrDefault("na-colour","white");
        if (!na.matches("(#[A-Fa-f0-9]{6}|[A-Za-z]+[0-9]*)")) throw new IllegalArgumentException("Use an R colour name or #RRGGBB for --na-colour");
        long rows=0, missing=0, outside=0;
        try (var reader=GwasE2gTsv.open(file); var writer=Files.newBufferedWriter(products.resolve("colours.tsv"))) {
            String header=reader.readLine();
            if (header==null) throw new IOException("Expected a TSV header in "+file);
            List<String> keys=Arrays.asList(header.split("\t",-1));
            if (keys.contains("edge_colour") || new HashSet<>(keys).size()!=keys.size() || !keys.contains(column))
                throw new IOException("Supply distinct columns including "+column+" and reserve edge_colour for the output");
            int col=keys.indexOf(column);
            writer.write(header+"\tedge_colour\n");
            String line;
            while ((line=reader.readLine())!=null) {
                rows++;
                String[] fields=line.split("\t",-1);
                if (fields.length!=keys.size()) throw new IOException("Wrong TSV width on data row "+rows);
                double x=value(fields[col]);
                String color=na;
                if (Double.isNaN(x)) missing++;
                else if (Double.isFinite(x) && (x<min || x>max)) outside++;
                else {
                    double position;
                    if (min<=max && zeroRange(min,max)) position=.5;
                    else if (min<=max && Double.isFinite(x)) position=.5+(x-midpoint)/(2*Math.max(Math.abs(min-midpoint),Math.abs(max-midpoint)));
                    else position=Double.NaN;
                    if (position>=0 && position<=1)
                        color=position<=.5 ? low.interpolate(mid,2*position) : mid.interpolate(high,2*position-1);
                    else outside++;
                }
                writer.write(line+"\t"+color+"\n");
            }
        }
        List<String> warnings=new ArrayList<>();
        if (outside>0 || missing>0) warnings.add("The scale assigned its missing colour to "+outside+" out-of-range or unplottable values and "+missing+" missing values. Check the colour limits and input column.");
        return Map.of("rows",rows,"outside_or_unplottable",outside,"missing",missing,"midpoint",midpoint,
            "limits",min<=max?List.of(min,max):List.of(),"warnings",warnings);
    }
}
