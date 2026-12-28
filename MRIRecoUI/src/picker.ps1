param([ValidateSet('file','folder','trajectory')][string]$Mode)
$ErrorActionPreference = 'Stop'
[Console]::OutputEncoding = [System.Text.UTF8Encoding]::new($false)
Add-Type -AssemblyName System.Windows.Forms
Add-Type -TypeDefinition @'
using System;
using System.Runtime.InteropServices;
public static class PickerWindow {
    [DllImport("user32.dll")] static extern IntPtr GetLastActivePopup(IntPtr owner);
    [DllImport("user32.dll")] static extern bool IsWindowVisible(IntPtr window);
    [DllImport("user32.dll")] static extern bool IsIconic(IntPtr window);
    [DllImport("user32.dll")] static extern bool ShowWindow(IntPtr window, int action);
    [DllImport("user32.dll")] static extern bool SetForegroundWindow(IntPtr window);
    [DllImport("user32.dll")] static extern IntPtr GetForegroundWindow();
    [DllImport("user32.dll")] static extern bool SetWindowPos(
        IntPtr window, IntPtr after, int x, int y, int width, int height, uint flags);

    public static bool Present(IntPtr owner) {
        IntPtr dialog = GetLastActivePopup(owner);
        if (dialog == IntPtr.Zero || dialog == owner || !IsWindowVisible(dialog)) return false;
        if (IsIconic(dialog)) ShowWindow(dialog, 9); // SW_RESTORE
        // Raise only our own dialog. Keep its OS-selected size and position.
        SetWindowPos(dialog, new IntPtr(-1), 0, 0, 0, 0, 0x0003);
        SetForegroundWindow(dialog);
        return GetForegroundWindow() == dialog && !IsIconic(dialog);
    }
}
'@
[System.Windows.Forms.Application]::EnableVisualStyles()
$owner = [System.Windows.Forms.Form]::new()
$owner.Text = 'MRIRecoUI - Local selection'
$owner.FormBorderStyle = 'None'
$owner.Width = 1
$owner.Height = 1
$owner.StartPosition = 'CenterScreen'
$owner.TopMost = $true
$owner.Show()
$owner.Activate()
# The native dialog starts its modal message loop after ShowDialog. A hidden
# console can otherwise leave the dialog behind the browser on Windows.
$timer = [System.Windows.Forms.Timer]::new()
$timer.Interval = 100
$deadline = [DateTime]::UtcNow.AddSeconds(3)
$timer.Add_Tick({
    if ([PickerWindow]::Present($owner.Handle)) {
        $owner.Text = "MRIRecoUI - Select $Mode"
        $timer.Stop()
    } elseif ([DateTime]::UtcNow -ge $deadline) {
        $timer.Stop()
    }
})
$timer.Start()
try {
    if ($Mode -eq 'folder') {
        $dialog = [System.Windows.Forms.FolderBrowserDialog]::new()
        $dialog.Description = 'MRIRecoUI - Select a series or Bruker scan folder'
        $dialog.ShowNewFolderButton = $false
        if ($dialog.ShowDialog($owner) -eq 'OK') { [Console]::WriteLine($dialog.SelectedPath) }
    } else {
        $dialog = [System.Windows.Forms.OpenFileDialog]::new()
        $dialog.Title = 'MRIRecoUI - Select one or more acquisitions'
        $dialog.Filter = 'MRI data|*.dat;*.mrd;*.h5;*.hdf5;*.c64;*.cfl;*.df;*.mat;*.npz;*.npy;*.jld2;*.csv|Siemens|*.dat|MRD|*.mrd;*.h5;*.hdf5|Arrays and specialist pairs|*.c64;*.cfl;*.df;*.mat;*.npz;*.npy;*.jld2;*.csv;*.tsv;*.txt|All files|*.*'
        $dialog.Multiselect = $Mode -eq 'file'
        if ($Mode -eq 'trajectory') {
            $dialog.Title = 'MRIRecoUI - Select trajectory file'
            $dialog.Filter = 'Trajectory|*.npz;*.npy;*.jld2;*.csv;*.mat|MATLAB|*.mat|Pulseq or NumPy|*.npz;*.npy|Julia|*.jld2|Numeric tables|*.csv;*.tsv;*.txt|All files|*.*'
        }
        if ($dialog.ShowDialog($owner) -eq 'OK') {
            foreach ($path in $dialog.FileNames) { [Console]::WriteLine($path) }
        }
    }
} finally {
    $timer.Dispose()
    if ($dialog) { $dialog.Dispose() }
    $owner.Dispose()
}
