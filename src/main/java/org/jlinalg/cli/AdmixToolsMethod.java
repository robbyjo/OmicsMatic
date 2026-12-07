/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

enum AdmixToolsMethod {
    DSTAT("qpDstat","712 755 970",
            "8b962561144f4c3a82d7174906fb066d25712634c4d0945fe7200dcf6a04d48c ede00d006c54678ff44dc067f5051566f69a689fd65a83998b64a919443684a8 b3703c53a5c908da2a485a8a103a8dc9dd6780b0d7a5a1119b2111dd7bed88a3",
            "f4mode printsd printssize inbreed jackweight",""),
    THREE("qp3Pop","412 435 650",
            "62db23f288005681364794171e931e177845a0612c230babd93f59e547d95c92 26225ff1140e345ced89b8f56cdcc4daea52cbd9441eb9ef8e7b8a767980d4f9 c82f5c84c2d0dbd0776e6cef8a00b587a5b982933bd3b0157026e35a68815e19",
            "inbreed outgroupmode jackweight","seed"),
    ADM("qpAdm","634 810 1201",
            "61aaa1a28da3c52e9c21ce3483a9415d962c5a5e5e9fb560b4a52b57f39d1f5b 88adb031071b57f874bf1ba195b9a0242096215ca21c7631ce57daf63f77af38 d939e9121449eef926c756e02522df0ad63c70be0b674599149502de3825b371",
            "allsnps details hires","seed diagplus"),
    WAVE("qpWave","400 410 1200",
            "bf4f71a8ca5aa0625a38ea75dfd5a4c353689a426b3ccb5bafd2f7078238417a 7d9657dc78f9898f5ed6d67e4630e1711ab6420888653afb97dcef0934a85251 d969300fae72a1cfdcf9a092207e69752354a08abb4489dcf128b4f433b04db8",
            "allsnps","maxrank"),
    GRAPH("qpGraph","6065 6450 7365",
            "43f93f0c0e78bce505c0f7be5e0b66a93f9d6a1765557131da93b5fd278a30a4 30d09a077f59ab02a8fc9a18233e400bea4f72523c9f28ebaf5bf528a176c498 9d1feb664a071d0b1158dbd2ceb222860db93eb4056b68b72176dc5d6ab5238b",
            "allsnps details hires lsqmode inbreed","seed diag zthresh outpop");

    static final List<String> RELEASES=List.of("2017-06-12","5.1","7.0.1");
    static final List<String> COMMITS=List.of("b4ca5993916c914a8f3ee6821cd7eb2354de45c0","0f626321ba6bfede857dad3d33d58687be72274f","3ec6835661c795cda9f118616321852fe0e47c6e");
    final String program;
    final List<String> versions;
    final List<String> hashes;
    final Set<String> booleans,numerics;

    AdmixToolsMethod(String program,String versions,String hashes,String booleans,String numerics) {
        this.program=program;
        this.versions=List.of(versions.split(" "));this.hashes=List.of(hashes.split(" "));
        this.booleans=Set.of(booleans.split(" "));this.numerics=numerics.isEmpty()?Set.of():Set.of(numerics.split(" "));
    }
    static AdmixToolsMethod of(String operation) throws IOException {
        for(var method:values()) if(operation.equals(method.program.toLowerCase(Locale.ROOT)+"-original")) return method;
        throw new IOException("Unknown ADMIXTOOLS operation "+operation);
    }
    boolean isRankTest() {return this==ADM || this==WAVE;}
    int release(String key) throws IOException {
        int i=RELEASES.indexOf(key);
        if(i<0) throw new IOException("Choose --release 2017-06-12, 5.1 or 7.0.1");
        return i;
    }
    Set<String> options() {
        var keys=new HashSet<>(Set.of("geno","snp","ind","release","runtime-dir","executable","binary-sha256","out",
                "timeout-seconds","blgsize","chrom","badsnps","gfromp"));
        keys.addAll(booleans);keys.addAll(numerics);
        if(isRankTest()) keys.addAll(List.of("left","right"));
        else if(this==GRAPH) keys.add("graph");
        else keys.add("populations");
        return keys;
    }
    Map<String,String> parameters(Map<String,String> o,int release,List<String> warnings) throws IOException {
        var p=new LinkedHashMap<String,String>();
        if(o.containsKey("outgroupmode") && this==THREE && release==0)
            throw new IOException("qp3Pop 412 did not support outgroupmode. Supply the ordered populations for its original f3 calculation or choose a newer release");
        for(String key:new TreeSet<>(booleans)) if(o.containsKey(key)) p.put(key,FollowupSupport.bool(o,key,false)?"YES":"NO");
        if(this==GRAPH && release==0 && p.containsKey("allsnps"))p.put("useallsnps",p.remove("allsnps"));
        if(o.containsKey("gfromp")) p.put("gfromp",FollowupSupport.bool(o,"gfromp",false)?"YES":"NO");
        for(String key:List.of("seed","maxrank","chrom")) if(o.containsKey(key)) p.put(key,Integer.toString(FollowupSupport.integer(o,key,0,key.equals("chrom")?1:0,Integer.MAX_VALUE)));
        for(String key:List.of("blgsize","diagplus","diag","zthresh")) if(o.containsKey(key)) {
            double x=FollowupSupport.number(o,key,0);
            if(x<0 || (key.equals("blgsize") && x==0)) throw new IOException("Invalid nonpositive value for --"+key);
            p.put(key,Double.toString(x));
        }
        if(o.containsKey("outpop")) {
            String pop=o.get("outpop");
            if(pop.isBlank() || pop.chars().anyMatch(c->Character.isWhitespace(c)||Character.isISOControl(c)) || pop.contains("#"))
                throw new IOException("Use a single population identifier in --outpop");
            p.put("outpop",pop);
        }
        if(this==GRAPH && release==2 && o.containsKey("hires"))
            warnings.add("qpGraph 7365 does not read the hires parameter. Its original output uses the program's own precision.");
        return p;
    }
}
