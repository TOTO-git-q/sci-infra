' Starts the resident services without a window. The package is found from this file's own place.
Set fso = CreateObject("Scripting.FileSystemObject")
root = fso.GetParentFolderName(fso.GetParentFolderName(WScript.ScriptFullName))
CreateObject("WScript.Shell").Run """" & root & "\.venvs\core\Scripts\pythonw.exe"" -X utf8 -B """ & root & "\scripts\services.py"" start", 0, False
