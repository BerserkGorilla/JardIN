JardIN in Olex2: installation
=============================

JardIN solves crystal structures by direct methods, intrinsic phasing or
charge flipping. These steps add it to Olex2, where it appears next to
SHELXS, SHELXT, olex2.solve and the other structure-solution programs.

You need Windows and Olex2 1.5 (or newer).


What is in this folder
----------------------

  JardIN.exe               the JardIN program (it also runs on its own)
  JardIN_Olex2_Setup.exe   adds JardIN to Olex2, or removes it again
  olex2\jardin.py          the Olex2 part of JardIN (the setup copies it)
  README_Olex2.txt         this file
  _internal\               files JardIN needs; leave them where they are

Keep the folder together: the setup and Olex2 expect these files side by
side.


Installing
----------

1. Put this JardIN folder where it can stay, for example in
   C:\Programs\JardIN or in your Documents folder. Olex2 remembers this
   location, so if you move the folder later, run the setup again.

2. Start Olex2 once and close it. This creates Olex2's settings for your
   Windows account, which the setup needs. (If you already use Olex2, just
   make sure it is closed.)

3. Double-click JardIN_Olex2_Setup.exe. A small window opens:
   - It finds Olex2 by itself. If you have several Olex2 versions, it lists
     them and asks which one to use.
   - If Olex2 is in Program Files, Windows asks for administrator rights.
     Say yes; the setup continues in a new window.
   - It shows what it is about to do and asks "Continue? [Y/n]". Press
     Enter.
   - It ends with "Start Olex2: JardIN is among the structure-solution
     programs." Press Enter to close the window.

4. Start Olex2 and open a structure. In the Solve settings, choose JardIN
   as the program and pick one of its methods:

     Intrinsic Phasing        good first choice for most structures
     Direct Methods           the classical tangent-formula approach
     Charge Flipping          the original charge-flipping algorithm
     Charge Flipping (AAR)    charge flipping with the AAR iteration

   Then click Solve as usual.


Windows warnings
----------------

The programs are not signed, so the first time you run them Windows may
show "Windows protected your PC". Click "More info", then "Run anyway".
Some antivirus programs are also suspicious of programs packed this way;
if yours blocks the setup, allow it for this folder.


Removing JardIN from Olex2
--------------------------

Close Olex2. Open a Command Prompt in this folder (in Explorer, type cmd
in the address bar and press Enter) and run:

    JardIN_Olex2_Setup.exe --uninstall

This removes everything the setup added. Then you can delete the folder.


If something goes wrong
-----------------------

"No Olex2 installation was found in the usual places"
    The setup then asks for the Olex2 folder (the one that contains
    olex2.exe). Paste its path and press Enter. You can find it by
    right-clicking the Olex2 shortcut and choosing "Open file location".

"this Olex2 has not been started yet on this account"
    Start Olex2 once, close it, and run the setup again (step 2 above).

"Olex2 is running"
    Close Olex2, then press Enter. Olex2 saves its settings when it closes
    and would undo part of the installation.

JardIN does not appear in Olex2's program list
    Make sure Olex2 was closed while the setup ran, then run the setup
    again. Running it twice does no harm.

Olex2 says it cannot find JardIN.exe
    The JardIN folder was probably moved or renamed. Run the setup again
    from its new location.

Anything else: send the text of the setup window, or of the Olex2 output
when the solution fails, to the person who gave you JardIN.


What the setup changes
----------------------

For the curious; you do not need this to use JardIN. In the Olex2 folder:

  util\pyUtil\PyToolLib\ExternalPrgParameters.py
      registers JardIN and its four methods
  params.phil
      adds JardIN and "Charge Flipping (AAR)" to Olex2's choices, and
      records where the JardIN folder is
  util\pyUtil\PyToolLib\method_imp\jardin.py
      copied from olex2\jardin.py

and, for your Windows account, the JardIN folder is added to Olex2's
program search path in %APPDATA%\Olex2Data\...\.options.

Before changing a file the first time, the setup keeps a copy of it with
".before-jardin" added to the name. Everything it adds is marked as coming
from JardIN, and --uninstall removes exactly that. Updating Olex2 may
replace these files; if JardIN disappears after an Olex2 update, run the
setup again.
