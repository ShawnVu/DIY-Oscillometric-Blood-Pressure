// Oscillometric Blood Pressure Reader — Raspberry Pi Pico 2 (Arduino IDE)
// Reads the amplified Omron 2SMPP-02 MEMS pressure sensor on GP26 (ADC0),
// averages 1,000 consecutive 12-bit samples (~60 Hz effective output rate),
// applies a 4-point linear gauge calibration, and streams pressure in mmHg.

const int PRESSURE_PIN = 26;
const uint16_t NUM_SAMPLES = 1000;

// 4-point linear calibration against analog sphygmomanometer gauge:
//   50 mmHg -> 0.51 V | 102 mmHg -> 1.21 V | 164 mmHg -> 2.05 V | 204 mmHg -> 2.60 V
const float CAL_SLOPE = 73.5f;   // mmHg / V
const float CAL_OFFSET = 12.6f;  // mmHg

void setup() {
  Serial.begin(9600);
  analogReadResolution(12);
  while (!Serial) {
    // Wait for USB serial connection
  }
}

void loop() {
  float averageReading = 0.0f;
  for (uint16_t i = 0; i < NUM_SAMPLES; i++) {
    averageReading += analogRead(PRESSURE_PIN) / (1.0f * NUM_SAMPLES);
  }

  float vPressure = averageReading * 3.3f / 4095.0f;
  float pressure = vPressure * CAL_SLOPE + CAL_OFFSET;
  Serial.printf("%f\n", pressure);
}
