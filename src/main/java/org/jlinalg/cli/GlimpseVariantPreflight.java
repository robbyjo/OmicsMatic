/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** Source-specific whole input cohort checks; excluded sites and questionable source values remain explicit. */
final class GlimpseVariantPreflight {
    private GlimpseVariantPreflight() { }
    enum Role { REFERENCE, LIKELIHOODS }
    record Inspection(GlimpseVariants.Header header,GlimpseVariants.Report input,GlimpseMarkers.Store markers,long selectedRows,
                      long biallelicRows,long sourceEligibleRows,long skippedMonomorphic,long missingReferenceAlleles,
                      long unphasedReferenceCells,long missingLikelihoodCells,long nonfiniteLikelihoodValues,int firstPosition,int lastPosition) { }
    static Inspection inspect(GlimpseRequest.Task task,String edition,GlimpseRequest.Variants file,Role role,
                              Path ledger,GlimpseRequest.Limits limits,Runnable check)throws IOException {
        var headers=new GlimpseVariants.Header[1];long[] count=new long[8];int[] bounds={0,0};boolean two=edition.equals("2.0.1");
        var targetNames=new HashSet<String>();for(var s:task.target().samples())targetNames.add(s.id());
        try(var writer=new GlimpseMarkers.Writer(ledger,limits,check)) {
            var report=GlimpseVariants.read(file,limits,new GlimpseVariants.Visitor() {
                @Override public void header(GlimpseVariants.Header header)throws IOException {
                    headers[0]=header;
                    if(role==Role.LIKELIHOODS&&!header.samples().equals(task.target().samples().stream().map(GlimpseRequest.Sample::id).toList()))
                        throw new IOException("Original likelihood cohort names/order differ from explicit target samples; no identity repair");
                    if(role==Role.REFERENCE&&(header.samples().isEmpty()||header.samples().stream().allMatch(s->task.settings().excludeMatchingReference()&&targetNames.contains(s))))
                        throw new IOException("Original selected reference has no available haplotype samples");
                }
                @Override public void row(GlimpseVariants.Row row)throws IOException {
                    check.run();if(!row.contig.equals(task.contig()))return;count[0]++;
                    if(row.alternates.size()!=1)return;count[1]++;if(bounds[0]==0)bounds[0]=row.position;bounds[1]=row.position;
                    boolean eligible=true;
                    if(role==Role.REFERENCE) {
                        int ac=-1,an=-1;
                        if(two) {
                            int[] acs=row.integerInfo("AC"),ans=row.integerInfo("AN");
                            if(acs==null||ans==null||acs.length!=1||ans.length!=1||acs[0]<0||ans[0]<acs[0])
                                throw new IOException("Original GLIMPSE2 requires scalar Int32 INFO/AC and INFO/AN with 0<=AC<=AN; preserve and correct the source separately");
                            ac=acs[0];an=ans[0];eligible=task.settings().keepMonomorphic()||Math.min(ac,an-ac)>0;
                            if(!eligible)count[3]++;
                        }
                        if(eligible) {
                            var gt=row.genotypes();if(gt==null||gt.width()<1||gt.width()>2)throw new IOException("Original GLIMPSE reference requires explicit haploid/diploid GT; no inferred haplotypes");
                            long actualAc=0,actualAn=0;
                            for(int s=0;s<gt.samples();s++) {
                                if(task.settings().excludeMatchingReference()&&targetNames.contains(headers[0].samples().get(s)))continue;
                                int n=0;boolean phased=true,missing=false;
                                for(int p=0;p<gt.width();p++) {
                                    int code=gt.codes()[s*gt.width()+p];if(code==ShapeitBcf.VECTOR_END)break;n++;actualAn++;
                                    // Original readers test (bcf_gt_allele(code)==1), including
                                    // their missing-as-reference behavior. Never fabricate a call.
                                    if(code!=ShapeitBcf.MISSING&&(code>>>1)-1==1)actualAc++;
                                    if(code==ShapeitBcf.MISSING||(code>>>1)==0) { count[4]++;missing=true; }
                                    if(p>0&&(code&1)==0)phased=false;
                                }
                                if(n<1||n>2)throw new IOException("Reference genotype has no admitted source ploidy");
                                if(n==2&&!missing&&!phased)count[5]++;
                            }
                            if(two&&(actualAc!=ac||actualAn!=an))throw new IOException("Original GLIMPSE2 would reject INFO/AC or AN inconsistent with GT; no counts are rewritten");
                        }
                    } else {
                        String field=task.settings().likelihoodField();
                        // Both original readers leave their likelihood buffer unchanged
                        // when bcf_get_format_* reports that this row has no PL/GL.
                        // Retain the absent field; never insert a synthetic vector.
                        if(!row.hasFormat(field))count[6]+=task.target().samples().size();
                        else for(int s=0;s<task.target().samples().size();s++) {
                            int[] values=row.likelihood(field,s);int missing=field.equals("PL")?ShapeitBcf.MISSING:0x7f800001;
                            if(values==null||values.length!=task.target().samples().get(s).ploidy()+1&&!(values.length==1&&values[0]==missing))
                                throw new IOException("Original target likelihood dimensions disagree with explicit haploid/diploid sample ploidy");
                            boolean absent=false;
                            for(int value:values)if(value==missing)absent=true;else if(field.equals("PL")) {
                                if(value<0)throw new IOException("Original PL must be nonnegative or explicitly missing; no clamping");
                            } else if(!Float.isFinite(Float.intBitsToFloat(value)))count[7]++;
                            if(absent)count[6]++;
                        }
                    }
                    if(eligible)count[2]++;writer.row(new GlimpseMarkers.Marker(row.position,row.reference,row.alternates.get(0),eligible));
                }
            },check);
            if(count[1]==0)throw new IOException("No declared biallelic task markers; no completed imputation or biological absence claimed");
            return new Inspection(headers[0],report,writer.finish(),count[0],count[1],count[2],count[3],count[4],count[5],count[6],count[7],bounds[0],bounds[1]);
        }
    }
}
