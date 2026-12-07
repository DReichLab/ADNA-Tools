package adnatools;

import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;

import org.junit.jupiter.api.Test;

public class DriverTests {
	@Test
	public void testBAM() {
		assertTrue(Driver.isBAMFilename("test.bam"));
	}
	
	@Test
	public void testLongBAM() {
		assertTrue(Driver.isBAMFilename("AGTTGGT_AAGCTAA_GCCTAAC-TGGACCG-ATTCGGT-CAAGTTA_GGAGTAC-TTCTACG-AAGACGT-CCTCGTA.prededup.clipped.sorted.bam"));
	}
	
	@Test
	public void testSAM() {
		assertFalse(Driver.isBAMFilename("test.sam"));
	}
	
	@Test
	public void testIndexBarcodeBAM() {
		assertTrue(Driver.isBAMFilename("AGTTGGT_AAGCTAA_GCCTAAC-TGGACCG-ATTCGGT-CAAGTTA_GGAGTAC-TTCTACG-AAGACGT-CCTCGTA.bam"));
	}
}
