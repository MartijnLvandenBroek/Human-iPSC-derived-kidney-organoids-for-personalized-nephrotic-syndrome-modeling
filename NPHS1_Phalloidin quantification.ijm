macro "PS_HEP measurements" {

	//Select folder images
	sourcePath = getDirectory("Please choose a Directory"); 
	goalPath=createGoalPath(sourcePath); 
	File.makeDirectory(goalPath); 
	name=File.getName(sourcePath);
	
	//Open images
	directoryList = getFileList(sourcePath); 
	if (directoryList.length > 0) {
		for (i = 0; i < directoryList.length; i++) {
			if (endsWith(directoryList[i], "/")) {
			imageList = getFileList(sourcePath + directoryList[i]); 
			for (j = 0; j < imageList.length; j++) {
			if (endsWith(imageList [j], ".tif")){
				imagePath = sourcePath + directoryList[i]+ imageList[j]; 
				id = openImage(imagePath);
				name = File.getName(directoryList[i]);
			}
		}
	
	//Set scale and measurements
	//run("Set Scale...", "distance=1 known=0.34 pixel=1 unit=um global");
	
	//NPHS1		
	//Thresholding and masking
	selectWindow("NPHS1.tif");
	run("Duplicate...", "title=[NPHS1 - duplicate.tif]");
	run("8-bit");
	run("Auto Threshold", "method=Huang ignore_white white");
	setOption("BlackBackground", true);
	run("Create Mask");
	run("Despeckle");
	run("Despeckle");
	run("Fill Holes");
	rename("Mask of NPHS1.tif");
	run("Duplicate...", "title=[Mask of NPHS1 - Duplicate.tif]");
	selectWindow("Mask of NPHS1.tif");
	run("Create Selection");
	roiManager("Add");
	roiManager("Select", 0);
	roiManager("Rename", "NPHS1_Area");
	selectWindow("Mask of NPHS1.tif");
	close();
	
	//NPHS1 measurement
	run("Set Measurements...", "area mean standard min feret's limit redirect=None decimal=3");
	selectWindow("NPHS1.tif");
	roiManager("Select", 0);
	run("Measure");
	saveAs("Results", goalPath + name + "_Area_Intensity_NPHS1.xls");
	run("Clear Results");
	
	//Phalloidin_Intensity/NPHS1 area		
	//Thresholding and masking
	selectWindow("Phalloidin.tif");
	run("Duplicate...", "title=[Phalloidin - measurement.tif]");
	run("Duplicate...", "title=[Phalloidin - duplicate.tif]");
	run("8-bit");
	roiManager("Select", 0);
	run("Clear Outside");
	roiManager("Show None");
	run("Auto Threshold", "method=Default ignore_white white");
	setOption("BlackBackground", true);
	run("Create Mask");
	rename("Mask of Phalloidin.tif");
	run("Duplicate...", "title=[Mask of Phalloidin - Duplicate.tif]");
	selectWindow("Mask of Phalloidin.tif");
	run("Create Selection");
	roiManager("Add");
	roiManager("Select", 1);
	roiManager("Rename", "Phalloidin_NPHS1_Area");
	selectWindow("Mask of Phalloidin.tif");
	close();

	//Phalloidin measurement
	run("Set Measurements...", "area mean standard min feret's limit redirect=None decimal=3");
	selectWindow("Phalloidin - measurement.tif");
	roiManager("Select", 1);
	run("Measure");
	saveAs("Results", goalPath + name + "_Area_Intensity_Phalloidin_NPHS1.xls");
	run("Clear Results");
	selectWindow("Phalloidin - measurement.tif");
	close();

	//Duplication of NPHS1
	selectWindow("NPHS1.tif");
	run("Duplicate...", "title=[NPHS1 - Selection.tif]");
	selectWindow("NPHS1.tif");
	close();
	selectWindow("NPHS1 - Selection.tif");
	run("Enhance Contrast", "saturated=0.45");
	
	//Include selections
	roiManager("Select", 0); 
	roiManager("Set Color", "yellow"); 
	roiManager("Set Line Width", 0);
 	roiManager("Select", 1); 
 	roiManager("Set Color", "cyan"); 
 	roiManager("Set Line Width", 0);
	roiManager("Show All"); 
 	run("Flatten");
	saveAs("Tiff", goalPath + name + "_ROI_merge.tif"); 
	close();

	//Reset and close ROI manager
	selectWindow("ROI Manager"); 
	roiManager("Reset"); 
	run("Close");
	
	//Close original image
	run("Close All");
	run("Clear Results");
	}
	}
	}
	
	function openImage(path) { 
		open(path);
		return getImageID();
		}
	function closeImage(id) {
		selectImage(id); 
		close();
		}
	function createGoalPath(sourcePath) { 
		index1=0 
		index2=lengthOf(sourcePath)-1;
		cleanPath=substring(sourcePath, index1, index2); 
		goalPath=cleanPath+"_merge and outlines"; 
		File.makeDirectory(sourcePath);
		return "" + goalPath + "/";
		}
	}
}

