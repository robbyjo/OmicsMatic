package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPInputStream;
import org.jlinalg.meta.GwamaMath;
import org.junit.jupiter.api.Test;
import static org.jlinalg.cli.NextflowFiles.*;
import static org.junit.jupiter.api.Assertions.*;

class GwamaMathTest {
    private static final String[] FIELDS = {"studies","beta","standardError","lower95Beta","upper95Beta","z","pValue","negativeLog10P",
        "q","qPValue","iSquared","oddsRatio","oddsRatioStandardError","lower95OddsRatio","upper95OddsRatio"};

    private static Map<?,?> reference() throws IOException {
        String external = System.getenv("OMICS_GWAMA_REFERENCE");
        var raw = external == null ? GwamaMathTest.class.getResourceAsStream("/org/jlinalg/omics/gwama/ORIGINAL-MATH-REFERENCE.json.gz")
            : Files.newInputStream(Path.of(external));
        if (raw == null) throw new IOException("Complete original GWAMA mathematical reference is missing");
        try (var in = new GZIPInputStream(raw)) { return object(SimpleJson.parse(utf8(in.readAllBytes()))); }
    }
    private static double original(String token) {
        return switch (token) {case "nan", "-nan" -> Double.NaN; case "inf" -> Double.POSITIVE_INFINITY;
            case "-inf" -> Double.NEGATIVE_INFINITY; default -> Double.parseDouble(token);};
    }
    private static double[] values(GwamaMath.Result r) {
        return new double[] {r.studies(),r.beta(),r.standardError(),r.lower95Beta(),r.upper95Beta(),r.z(),r.pValue(),r.negativeLog10P(),
            r.q(),r.qPValue(),r.iSquared(),r.oddsRatio(),r.oddsRatioStandardError(),r.lower95OddsRatio(),r.upper95OddsRatio()};
    }
    private static void close(double expected, double actual, String field, String label) {
        if (Double.isNaN(expected)) { assertTrue(Double.isNaN(actual),label+" "+field); return; }
        if (Double.isInfinite(expected) || expected == 0 && field.equals("pValue")) {assertEquals(expected,actual,label+" "+field);return;}
        double tolerance = field.equals("pValue") ? 2e-12*Math.abs(expected)+16*Double.MIN_VALUE : 2e-12*Math.max(1,Math.abs(expected));
        assertEquals(expected,actual,tolerance,label+" "+field);
    }
    private static long[] compare(boolean large) throws Exception {
        var fixture=reference(); assertFalse((Boolean)fixture.get("java_used_to_generate_references"));
        assertFalse((Boolean)fixture.get("original_source_patched"));
        assertEquals(GwamaMath.ORIGINAL_SOURCE_SHA256,text(object(fixture.get("source_archive")).get("sha256")));
        assertEquals(10,list(fixture.get("cases")).size());
        long count=0,inputs=0,compared=0;
        for(Object raw:list(fixture.get("cases"))){
            var c=object(raw);String name=text(c.get("case"));
            if(name.startsWith("complete-") != large)continue;
            boolean binary=(Boolean)c.get("binary"),random=(Boolean)c.get("random_effect");
            List<?> variants=list(c.get("variants"));
            assertEquals(integer(c.get("complete_variants"),1,Long.MAX_VALUE),variants.size());
            long caseInputs=0;
            for(Object v:variants){
                var row=object(v);var members=list(row.get("inputs"));double[] b=new double[members.size()],se=new double[b.length];
                for(int i=0;i<b.length;i++){
                    var input=object(members.get(i));double a=Double.parseDouble(text(input.get("first"))),s=Double.parseDouble(text(input.get("second")));
                    b[i]=binary?Math.log(a):a;se[i]=binary?GwamaMath.logOddsStandardError(a,s):s;
                }
                var fit=GwamaMath.fit(b,se,random?GwamaMath.Model.DERSIMONIAN_LAIRD:GwamaMath.Model.FIXED_EFFECT,
                    ((Number)c.get("explicit_output_lambda")).doubleValue());
                var expected=object(row.get("original_marker_values"));var actual=values(fit);
                String label=name+"/"+text(row.get("id"));
                for(int j=0;j<FIELDS.length;j++)close(original(text(expected.get(FIELDS[j]))),actual[j],FIELDS[j],label);
                assertEquals(fit.pValue()==0,fit.pValueUnderflow());
                assertEquals(!Double.isFinite(fit.oddsRatio())||!Double.isFinite(fit.oddsRatioStandardError())
                    ||!Double.isFinite(fit.lower95OddsRatio())||!Double.isFinite(fit.upper95OddsRatio()),fit.oddsRatioOverflow());
                count++;caseInputs+=b.length;compared+=FIELDS.length;
            }
            assertEquals(integer(c.get("complete_input_rows"),1,Long.MAX_VALUE),caseInputs);inputs+=caseInputs;
        }
        return new long[]{count,inputs,compared};
    }

    @Test void everyOriginalSmallFixedRandomBinarySingleAndOutputLambdaCaseMatches() throws Exception {
        assertEquals(72,compare(false)[0]);
    }
    @Test void bothComplete1025VariantEightCohortModelsMatchWithoutSampling() throws Exception {
        long[] counts=compare(true);assertEquals(2050,counts[0]);assertTrue(counts[1]>15000);assertEquals(30750,counts[2]);
    }
    @Test void p074InterceptInflationUsesOnlyValuesAboveOne() {
        assertEquals(0.2,GwamaMath.inflateStandardError(0.2,1));
        assertEquals(0.2,GwamaMath.inflateStandardError(0.2,0.8));
        assertEquals(0.2,GwamaMath.inflateStandardError(0.2,-0.5));
        assertEquals(0.4,GwamaMath.inflateStandardError(0.2,4));
        assertThrows(IllegalArgumentException.class,()->GwamaMath.inflateStandardError(0,2));
        assertThrows(IllegalArgumentException.class,()->GwamaMath.inflateStandardError(0.1,Double.NaN));
        assertThrows(ArithmeticException.class,()->GwamaMath.inflateStandardError(Double.MAX_VALUE,4));
    }
    @Test void p074MafBoundaryAndCountsAreLiteral() {
        assertFalse(GwamaMath.retainP074(0.001,1));assertTrue(GwamaMath.retainP074(0.001,2));
        assertFalse(GwamaMath.retainP074(Math.nextDown(0.001),3));assertTrue(GwamaMath.retainP074(Math.nextDown(0.001),4));
        assertTrue(GwamaMath.retainP074(0.5,2));assertFalse(GwamaMath.retainP074(0,0));
        assertThrows(IllegalArgumentException.class,()->GwamaMath.retainP074(0.51,4));
        assertThrows(IllegalArgumentException.class,()->GwamaMath.retainP074(Double.NaN,4));
        assertThrows(IllegalArgumentException.class,()->GwamaMath.retainP074(0.01,-1));
    }
    @Test void p074SensitivityBoundaryIsStrictAndNeverRoundedToPoint0002() {
        double threshold=0.05/261.0;
        assertFalse(GwamaMath.randomSensitivityP074(threshold));assertTrue(GwamaMath.randomSensitivityP074(Math.nextDown(threshold)));
        assertFalse(GwamaMath.randomSensitivityP074(0.000195));assertTrue(0.000195<0.0002);
        assertThrows(IllegalArgumentException.class,()->GwamaMath.randomSensitivityP074(-1));
    }
    @Test void binarySourceConversionUsesLowerConfidenceLimitAndLiteralOnePoint96() {
        assertEquals((Math.log(1.2)-Math.log(1.1))/1.96,GwamaMath.logOddsStandardError(1.2,1.1));
        assertThrows(IllegalArgumentException.class,()->GwamaMath.logOddsStandardError(1.2,1.2));
        assertThrows(IllegalArgumentException.class,()->GwamaMath.logOddsStandardError(1.2,0));
        assertThrows(IllegalArgumentException.class,()->GwamaMath.logOddsStandardError(Double.POSITIVE_INFINITY,1));
    }
    @Test void outputGenomicControlChangesOnlyAssociationProbability() {
        double[] b={0.2,-0.1,0.7},se={0.1,0.2,0.3};
        var a=GwamaMath.fit(b,se,GwamaMath.Model.FIXED_EFFECT);
        var c=GwamaMath.fit(b,se,GwamaMath.Model.FIXED_EFFECT,3);
        assertEquals(a.beta(),c.beta());assertEquals(a.standardError(),c.standardError());assertEquals(a.z(),c.z());
        assertEquals(a.lower95Beta(),c.lower95Beta());assertEquals(a.upper95Beta(),c.upper95Beta());assertEquals(a.qPValue(),c.qPValue());
        assertTrue(c.pValue()>a.pValue());assertEquals(a,GwamaMath.fit(b,se,GwamaMath.Model.FIXED_EFFECT,0.8));
    }
    @Test void originalPolynomialTailIsDistinctFromGeneralNormalInference() {
        var fit=GwamaMath.fit(new double[]{0.2,-0.1},new double[]{0.1,0.2},GwamaMath.Model.FIXED_EFFECT);
        double normal=2*jdistlib.Normal.cumulative(-Math.abs(fit.z()),0,1,true,false);
        assertTrue(Math.abs(normal-fit.pValue())>1e-6);
        assertEquals(0.117518,fit.pValue(),0.5e-6);
    }
    @Test void completeInputPopulationCannotSilentlyDropLateInvalidStudies() {
        for(double invalid:new double[]{Double.NaN,Double.POSITIVE_INFINITY,Double.NEGATIVE_INFINITY}){
            assertThrows(IllegalArgumentException.class,()->GwamaMath.fit(new double[]{0.1,0.2,invalid},new double[]{1,1,1},GwamaMath.Model.FIXED_EFFECT));
            assertThrows(IllegalArgumentException.class,()->GwamaMath.fit(new double[]{0.1,0.2,0.3},new double[]{1,1,invalid},GwamaMath.Model.FIXED_EFFECT));
        }
        assertThrows(IllegalArgumentException.class,()->GwamaMath.fit(new double[]{1,2},new double[]{1},GwamaMath.Model.FIXED_EFFECT));
        assertThrows(IllegalArgumentException.class,()->GwamaMath.fit(new double[0],new double[0],GwamaMath.Model.FIXED_EFFECT));
        assertThrows(IllegalArgumentException.class,()->GwamaMath.fit(new double[]{1},new double[]{-1},GwamaMath.Model.FIXED_EFFECT));
    }
    @Test void numericalOverflowOrUnderflowIsAnExplicitFailure() {
        assertThrows(ArithmeticException.class,()->GwamaMath.fit(new double[]{1},new double[]{Double.MIN_NORMAL},GwamaMath.Model.FIXED_EFFECT));
        assertThrows(ArithmeticException.class,()->GwamaMath.fit(new double[]{Double.MAX_VALUE},new double[]{1},GwamaMath.Model.FIXED_EFFECT));
        assertThrows(ArithmeticException.class,()->GwamaMath.fit(new double[]{1},new double[]{Double.MAX_VALUE},GwamaMath.Model.FIXED_EFFECT));
    }
    @Test void singleStudyMissingHeterogeneityAndTailOrDisplayOverflowRemainVisible() {
        var one=GwamaMath.fit(new double[]{0},new double[]{0.2},GwamaMath.Model.FIXED_EFFECT);
        assertTrue(Double.isNaN(one.iSquared()));assertEquals(1,one.qPValue());
        var extreme=GwamaMath.fit(new double[]{1000},new double[]{1},GwamaMath.Model.FIXED_EFFECT);
        assertTrue(extreme.pValueUnderflow());assertEquals(Double.POSITIVE_INFINITY,extreme.negativeLog10P());assertTrue(extreme.oddsRatioOverflow());
    }
    @Test void inputsRemainUnchangedAndDerSimonianLairdHeterogeneityIsSeparateFromOutputPAdjustment() {
        double[] b={0.2,-0.1,0.7},se={0.1,0.2,0.3},bc=b.clone(),sc=se.clone();
        var fixed=GwamaMath.fit(b,se,GwamaMath.Model.FIXED_EFFECT);
        var random=GwamaMath.fit(b,se,GwamaMath.Model.DERSIMONIAN_LAIRD);
        assertArrayEquals(bc,b);assertArrayEquals(sc,se);assertEquals(3,random.studies());assertTrue(random.tauSquared()>0);
        assertEquals(fixed.q(),random.q());assertEquals(fixed.qPValue(),random.qPValue());assertEquals(fixed.iSquared(),random.iSquared());
        assertTrue(random.standardError()>fixed.standardError());
    }
}
