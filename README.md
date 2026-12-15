# Stimm-Protokoll

Android-App zur Selbstmessung der Stimme: Ein gehaltenes „Aaa“ wird aufgenommen, daraus werden
**CPPS** (Cepstral Peak Prominence Smoothed) und **HNR** (Harmonics-to-Noise Ratio) berechnet und
als Verlauf angezeigt. Zu frei wählbaren Zeiten erinnert die App per Benachrichtigung.

- Die App-Oberfläche liegt in `app/src/main/assets/index.html` (HTML/JavaScript, Analyse läuft auf dem Gerät).
- Die Android-Hülle (`MainActivity.java`) gibt ihr Mikrofon, Dateiauswahl und Erinnerungen.
- Bei jedem Push auf `main` baut GitHub Actions die Datei `Stimm-Protokoll.apk` und legt sie unter **Releases** ab.

## Messmethode

`app/src/main/assets/praat-voice.js` ist eine Übertragung des Praat-Quellcodes (praat.org) nach JavaScript:

- **CPPS** wie Praat 6.0.40 mit den Einstellungen aus Murton, Hillman & Mehta (2020):
  `To PowerCepstrogram: 60, 0.002, 5000, 50` und
  `Get CPPS: no, 0.01, 0.001, 60, 330, 0.05, parabolic, 0.001, 0, Straight, Robust`
- **HNR** wie `To Harmonicity (cc): 0.01, 75, 0.1, 1.0` und `Get mean: 0, 0`

Geprüft gegen echtes Praat an 64 künstlichen Stimmen und 9 echten Aufnahmen: Abweichung höchstens 0,001 dB.

**Lizenz:** Praat steht unter der GPL v3. Weil `praat-voice.js` aus Praat-Code abgeleitet ist, gilt für diese Datei
(und damit für die App als Ganzes, sobald sie weitergegeben wird) ebenfalls die GPL v3 oder später.

Alle Messwerte bleiben auf dem Handy. Die Werte sind nur mit eigenen Messungen vergleichbar und ersetzen keine
Messung in der Logopädie.

Hinweis: `app/stimm.keystore` ist ein fester Signierschlüssel, damit neue Versionen als Update installiert werden.
Für eine Veröffentlichung im Play Store braucht es einen eigenen, geheim gehaltenen Schlüssel.
