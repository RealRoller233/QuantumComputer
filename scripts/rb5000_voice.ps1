param([string]$Folder = "runs/film")
$ErrorActionPreference = "Stop"
Add-Type -AssemblyName System.Speech
$voice = New-Object System.Speech.Synthesis.SpeechSynthesizer
try {
    $voice.SelectVoice("Microsoft Huihui Desktop")
    $voice.Rate = 0
    $lines = Get-Content -LiteralPath (Join-Path $Folder "lines.txt") -Encoding UTF8
    $i = 0
    foreach ($sentence in $lines) {
        $file = Join-Path (Resolve-Path -LiteralPath $Folder).Path "$i.wav"
        $voice.SetOutputToWaveFile($file)
        $voice.Speak($sentence)
        $voice.SetOutputToNull()
        $i++
    }
} finally {
    $voice.Dispose()
}
