// Oscillometric Blood Pressure Live Plotter & Logger (Processing / Java)
// Displays a scrolling 0-200 mmHg pressure trace from the Raspberry Pi Pico 2
// with physiological reference lines (60-140 mmHg). Press any key to export
// the recorded trace to a timestamped/indexed .txt file.

import processing.serial.*;

Serial myPort;

int HEIGHT = 600;
int WIDTH  = 1200;

float newdata = 0;
boolean freshData = false;

float[] data = new float[WIDTH];
int saveIndex = 0;

float yMin = 0;
float yMax = 200;

int LOGSIZE = 10000;
float[] logData = new float[LOGSIZE];
int logCount = 0;

void settings() {
  size(WIDTH, HEIGHT);
}

void setup() {
  // Update "COM3" to match your Raspberry Pi Pico 2 serial port
  myPort = new Serial(this, "COM3", 9600);
  myPort.bufferUntil('\n');

  for (int k = 0; k < WIDTH; k++) data[k] = 0;
  for (int k = 0; k < LOGSIZE; k++) logData[k] = 0;
}

void draw() {
  background(255);

  drawRefLine(60);
  drawRefLine(80);
  drawRefLine(100);
  drawRefLine(120);
  drawRefLine(140);

  if (freshData) {
    data[WIDTH - 1] = newdata;
    for (int k = 0; k < WIDTH - 1; k++) {
      data[k] = data[k + 1];
    }
    if (logCount < LOGSIZE) {
      logData[logCount] = newdata;
      logCount++;
    }
    freshData = false;
  }

  stroke(0);
  for (int k = 0; k < WIDTH; k++) {
    float y = map(data[k], yMin, yMax, HEIGHT, 0);
    point(k, y);
  }

  fill(0);
  textSize(16);
  text("mmHg: " + nf(data[WIDTH - 1], 0, 1), 10, 20);
  text("saved points: " + logCount, 10, 40);
  text("press any key to save", 10, 60);
}

void drawRefLine(float mmHg) {
  stroke(200);
  float y = map(mmHg, yMin, yMax, HEIGHT, 0);
  line(0, y, WIDTH, y);
  fill(0);
  textSize(14);
  text(int(mmHg) + " mmHg", 10, y - 4);
}

void serialEvent(Serial port) {
  String inputString = port.readStringUntil('\n');
  if (inputString == null) return;

  inputString = trim(inputString);
  if (inputString.length() == 0) return;

  newdata = float(inputString);
  freshData = true;
}

void keyPressed() {
  String[] lines = new String[logCount];
  for (int k = 0; k < logCount; k++) {
    lines[k] = nf(logData[k], 0, 3);
  }
  saveStrings("bp_data_" + str(saveIndex) + ".txt", lines);
  saveIndex++;
  logCount = 0;
}
