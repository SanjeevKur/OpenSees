set currentDir [pwd]
set openSeesDir "$currentDir/.."
set coreDir  "$currentDir/core"
set coreList "$currentDir/coreList";


# procedure to go through the directories and clean out stuff
# a line of coreList: the file, and the subdirectory of core it goes to if it is
# included with one
proc copyIt {openSeesDir fileName subDir coreDir} {
    set dirFile $openSeesDir
    set dirFile [file join $dirFile $fileName]
    set coreDir [file join $coreDir $subDir]
    file mkdir $coreDir
    file copy -force $dirFile $coreDir
}


proc makeCore {openSeesDir coreList coreDir} {

    file mkdir $coreDir

    set pwd [pwd]
    set pwd [file join $pwd "core"]

    set inFileID [open $coreList r]

    foreach line [split [read $inFileID] \n] {

	if {[llength $line] == 0} {
	    # Blank line --> do nothing
	    continue
	} else {
	    copyIt $openSeesDir [lindex $line 0] [lindex $line 1] $coreDir
	}
    }

    puts "DONE copying files from $coreList to $coreDir"
}

makeCore $openSeesDir $coreList $coreDir