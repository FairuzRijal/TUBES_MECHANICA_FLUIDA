/*
 * Sistem Akuisisi Data Pengereman Cakram Hidraulik (Arduino Uno/Nano)
 * Proyek Fisika Terapan (FISTER)
 * Studi Kasus: Pemodelan Sistem Rem Cakram Hidraulik Ford F-750 (Skala Lab)
 *
 * Sensor:
 * 1. Transduser Tekanan Hidraulik (0 - 1.2 MPa / 0 - 12 bar, output 0.5 - 4.5 V) -> Pin A0
 * 2. Rotary Encoder Inkremental (600 PPR, Kanal A & B) -> Pin D2 (INT0), D3 (INT1)
 *
 * Output Serial CSV (115200 baud):
 * t_s,P_bar,pulses,omega_rad_s
 */

#include <Arduino.h>

// --- Konfigurasi Pin ---
const uint8_t PIN_PRESSURE = A0;
const uint8_t PIN_ENC_A    = 2;  // Interrupt 0
const uint8_t PIN_ENC_B    = 3;  // Interrupt 1

// --- Parameter Kalibrasi Sensor ---
const float V_REF          = 5.00;     // Tegangan referensi ADC (V)
const int   ADC_MAX        = 1023;     // Resolusi 10-bit
const float V_MIN_SENSOR   = 0.50;     // Tegangan nol tekanan (0 bar)
const float V_MAX_SENSOR   = 4.50;     // Tegangan skala penuh
const float P_MAX_BAR      = 12.00;    // Tekanan maksimum sensor (bar = 1.2 MPa)

const float ENCODER_PPR    = 600.0;    // Pulsa per putaran (1x decoding pada rising edge A)
const unsigned long SAMPLE_INTERVAL_MS = 20; // Frekuensi sampling 50 Hz

// --- Variabel Volatil Interrupt ---
volatile long pulseCount = 0;

// --- Variabel Waktu ---
unsigned long startTimeMs = 0;
unsigned long lastSampleMs = 0;
long lastPulseCount = 0;

void isrEncoderA() {
  // Membaca arah putaran menggunakan kanal B
  if (digitalRead(PIN_ENC_B) == LOW) {
    pulseCount++;
  } else {
    pulseCount--;
  }
}

float readPressureBar() {
  // Rata-rata 8 sampel ADC untuk meredam derau listrik
  long adcSum = 0;
  for (int i = 0; i < 8; i++) {
    adcSum += analogRead(PIN_PRESSURE);
  }
  float adcAvg = adcSum / 8.0;
  float voltage = (adcAvg / ADC_MAX) * V_REF;

  float pressureBar = ((voltage - V_MIN_SENSOR) / (V_MAX_SENSOR - V_MIN_SENSOR)) * P_MAX_BAR;
  if (pressureBar < 0.0) {
    pressureBar = 0.0;
  }
  return pressureBar;
}

void setup() {
  Serial.begin(115200);
  pinMode(PIN_ENC_A, INPUT_PULLUP);
  pinMode(PIN_ENC_B, INPUT_PULLUP);

  attachInterrupt(digitalPinToInterrupt(PIN_ENC_A), isrEncoderA, RISING);

  delay(500);
  Serial.println("t_s,P_bar,pulses,omega_rad_s");
  startTimeMs = millis();
  lastSampleMs = startTimeMs;
}

void loop() {
  unsigned long nowMs = millis();
  if (nowMs - lastSampleMs >= SAMPLE_INTERVAL_MS) {
    float dt = (nowMs - lastSampleMs) / 1000.0;
    float tElapsed = (nowMs - startTimeMs) / 1000.0;

    // Salin penghitung pulsa secara atomik
    noInterrupts();
    long currentPulses = pulseCount;
    interrupts();

    long deltaPulses = currentPulses - lastPulseCount;
    float revPerSec = (deltaPulses / ENCODER_PPR) / dt;
    float omegaRadS = revPerSec * 2.0 * PI;

    float pressureBar = readPressureBar();

    Serial.print(tElapsed, 4);
    Serial.print(",");
    Serial.print(pressureBar, 4);
    Serial.print(",");
    Serial.print(currentPulses);
    Serial.print(",");
    Serial.println(omegaRadS, 4);

    lastPulseCount = currentPulses;
    lastSampleMs = nowMs;
  }
}
