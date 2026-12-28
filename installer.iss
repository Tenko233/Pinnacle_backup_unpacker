; Inno Setup script for Pinnacle Backup DICOM Exporter
#define MyAppName "Pinnacle 备份 DICOM 导出工具"
#define MyAppVersion "1.0.0"
#define MyAppExeName "PinnacleBackupExporter.exe"
#define MyProjectDir "."

[Setup]
AppId={{8E3F2A64-5F5C-4D5C-9C1D-2B6C0F8E4A11}
AppName={#MyAppName}
AppVersion={#MyAppVersion}
AppPublisher=Pinnacle Backup DICOM Exporter
DefaultDirName={autopf}\PinnacleBackupExporter
DefaultGroupName={#MyAppName}
DisableProgramGroupPage=yes
OutputDir={#MyProjectDir}\dist
OutputBaseFilename=PinnacleBackupExporter_Setup
SetupIconFile={#MyProjectDir}\assets\app_icon.ico
Compression=lzma2
SolidCompression=yes
WizardStyle=modern
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog

[Languages]
Name: "chinesesimplified"; MessagesFile: "compiler:Languages\ChineseSimplified.isl"
Name: "english"; MessagesFile: "compiler:Default.isl"

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"; Flags: unchecked

[Files]
Source: "{#MyProjectDir}\dist\PinnacleBackupExporter.exe"; DestDir: "{app}"; Flags: ignoreversion
Source: "{#MyProjectDir}\README.md"; DestDir: "{app}"; Flags: ignoreversion
Source: "{#MyProjectDir}\LICENSE"; DestDir: "{app}"; Flags: ignoreversion

[Icons]
Name: "{group}\{#MyAppName}"; Filename: "{app}\{#MyAppExeName}"
Name: "{autodesktop}\{#MyAppName}"; Filename: "{app}\{#MyAppExeName}"; Tasks: desktopicon

[Run]
Filename: "{app}\{#MyAppExeName}"; Description: "{cm:LaunchProgram,{#MyAppName}}"; Flags: nowait postinstall skipifsilent