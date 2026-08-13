#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>
#include <cstdlib>
#include <ctime>
#include <map>

using namespace std;

struct StepParams {
    double twist;
    double roll;
    double tilt;
    double shift;
    double slide;
    double rise;
};

map<string, StepParams> stepTable;

void loadStepTable() {
    stepTable["AA"] = {35.6, 0.7, -1.4, -0.05, -0.19, 3.32};
    stepTable["AT"] = {31.5, -1.4, 0.0, 0.0, -0.53, 3.39};
    stepTable["AC"] = {31.9, 0.5, -0.6, 0.16, -0.15, 3.33};
    stepTable["AG"] = {31.3, 3.5, -1.5, 0.11, -0.31, 3.32};
    stepTable["TA"] = {36.0, 6.5, 0.0, 0.0, 0.05, 3.51};
    stepTable["TT"] = {35.6, 0.7, 1.4, 0.05, -0.19, 3.32};
    stepTable["TC"] = {32.9, 3.9, 1.6, -0.02, -0.02, 3.24};
    stepTable["TG"] = {34.4, 5.3, 0.0, 0.29, -0.14, 3.20};
    stepTable["CA"] = {34.4, 5.3, 0.0, -0.29, -0.14, 3.20};
    stepTable["CT"] = {31.3, 3.5, 1.5, -0.11, -0.31, 3.32};
    stepTable["CC"] = {33.6, 3.3, 0.0, 0.07, -0.42, 3.31};
    stepTable["CG"] = {29.8, 4.6, 0.0, 0.0, 0.57, 3.51};
    stepTable["GA"] = {32.9, 3.9, -1.6, 0.02, -0.02, 3.24};
    stepTable["GT"] = {31.9, 0.5, 0.6, -0.16, -0.15, 3.33};
    stepTable["GC"] = {36.9, -0.1, 0.0, 0.0, -0.11, 3.38};
    stepTable["GG"] = {33.6, 3.3, 0.0, -0.07, -0.42, 3.31};
}

double degToRad(double deg) {
    return deg * 3.14159265358979 / 180.0;
}

// this rotation matrix stuff is rough but it works so leaving it
void makeRotMatrix(double twist, double roll, double tilt, double mat[3][3]) {
    double t = degToRad(twist);
    double r = degToRad(roll);
    double tl = degToRad(tilt);

    double rz[3][3] = {
        {cos(t), -sin(t), 0},
        {sin(t), cos(t), 0},
        {0, 0, 1}
    };

    double ry[3][3] = {
        {cos(r), 0, sin(r)},
        {0, 1, 0},
        {-sin(r), 0, cos(r)}
    };

    double rx[3][3] = {
        {1, 0, 0},
        {0, cos(tl), -sin(tl)},
        {0, sin(tl), cos(tl)}
    };

    double temp[3][3];
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            temp[i][j] = 0;
            for (int k = 0; k < 3; k++) {
                temp[i][j] += rz[i][k] * ry[k][j];
            }
        }
    }

    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            mat[i][j] = 0;
            for (int k = 0; k < 3; k++) {
                mat[i][j] += temp[i][k] * rx[k][j];
            }
        }
    }
}

void matMultiply(double a[3][3], double b[3][3], double result[3][3]) {
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            double sum = 0;
            for (int k = 0; k < 3; k++) {
                sum = sum + a[i][k] * b[k][j];
            }
            result[i][j] = sum;
        }
    }
}

void matVecMultiply(double m[3][3], double v[3], double out[3]) {
    for (int i = 0; i < 3; i++) {
        out[i] = 0;
        for (int j = 0; j < 3; j++) {
            out[i] += m[i][j] * v[j];
        }
    }
}

string readSequenceFromFile(string path) {
    ifstream file(path);
    string line;
    string seq = "";
    if (!file.is_open()) {
        cout << "couldnt open file " << path << endl;
        return seq;
    }
    while (getline(file, line)) {
        if (line.size() == 0) continue;
        if (line[0] == '>') continue;
        for (int i = 0; i < line.size(); i++) {
            char c = toupper(line[i]);
            if (c == 'A' || c == 'C' || c == 'G' || c == 'T') {
                seq += c;
            }
        }
    }
    file.close();
    return seq;
}

bool validateSequence(string seq) {
    for (int i = 0; i < seq.size(); i++) {
        char c = seq[i];
        if (c != 'A' && c != 'C' && c != 'G' && c != 'T') {
            return false;
        }
    }
    if (seq.size() < 2) return false;
    return true;
}

vector<vector<double>> buildCoordinates(string seq) {
    vector<vector<double>> coords;

    double pos[3] = {0.0, 0.0, 0.0};
    double orient[3][3] = {
        {1,0,0},
        {0,1,0},
        {0,0,1}
    };

    vector<double> firstPoint;
    firstPoint.push_back(pos[0]);
    firstPoint.push_back(pos[1]);
    firstPoint.push_back(pos[2]);
    coords.push_back(firstPoint);

    for (int i = 0; i < seq.size() - 1; i++) {
        string step = "";
        step += seq[i];
        step += seq[i+1];

        StepParams p;
        if (stepTable.find(step) != stepTable.end()) {
            p = stepTable[step];
        } else {
            p.twist = 34.0;
            p.roll = 0.0;
            p.tilt = 0.0;
            p.shift = 0.0;
            p.slide = 0.0;
            p.rise = 3.3;
        }

        double localRot[3][3];
        makeRotMatrix(p.twist, p.roll, p.tilt, localRot);

        double newOrient[3][3];
        matMultiply(orient, localRot, newOrient);

        double localTrans[3] = {p.shift, p.slide, p.rise};
        double worldTrans[3];
        matVecMultiply(orient, localTrans, worldTrans);

        pos[0] = pos[0] + worldTrans[0];
        pos[1] = pos[1] + worldTrans[1];
        pos[2] = pos[2] + worldTrans[2];

        for (int a = 0; a < 3; a++) {
            for (int b = 0; b < 3; b++) {
                orient[a][b] = newOrient[a][b];
            }
        }

        vector<double> point;
        point.push_back(pos[0]);
        point.push_back(pos[1]);
        point.push_back(pos[2]);
        coords.push_back(point);
    }

    return coords;
}

double distanceBetween(vector<double> a, vector<double> b) {
    double dx = a[0] - b[0];
    double dy = a[1] - b[1];
    double dz = a[2] - b[2];
    return sqrt(dx*dx + dy*dy + dz*dz);
}

double computeCurvatureAt(vector<vector<double>>& coords, int idx) {
    if (idx <= 0 || idx >= coords.size() - 1) return 0.0;

    double v1[3], v2[3];
    for (int i = 0; i < 3; i++) {
        v1[i] = coords[idx][i] - coords[idx-1][i];
        v2[i] = coords[idx+1][i] - coords[idx][i];
    }

    double dot = v1[0]*v2[0] + v1[1]*v2[1] + v1[2]*v2[2];
    double mag1 = sqrt(v1[0]*v1[0] + v1[1]*v1[1] + v1[2]*v1[2]);
    double mag2 = sqrt(v2[0]*v2[0] + v2[1]*v2[1] + v2[2]*v2[2]);

    if (mag1 == 0 || mag2 == 0) return 0.0;

    double cosAngle = dot / (mag1 * mag2);
    if (cosAngle > 1.0) cosAngle = 1.0;
    if (cosAngle < -1.0) cosAngle = -1.0;

    return acos(cosAngle);
}

vector<double> extractFeatures(string seq, int windowStart, int windowSize) {
    vector<double> feats;
    int countA = 0, countT = 0, countC = 0, countG = 0;

    for (int i = windowStart; i < windowStart + windowSize && i < seq.size(); i++) {
        if (seq[i] == 'A') countA++;
        else if (seq[i] == 'T') countT++;
        else if (seq[i] == 'C') countC++;
        else if (seq[i] == 'G') countG++;
    }

    double total = countA + countT + countC + countG;
    if (total == 0) total = 1;

    feats.push_back(countA / total);
    feats.push_back(countT / total);
    feats.push_back(countC / total);
    feats.push_back(countG / total);

    int gcCount = countG + countC;
    feats.push_back(gcCount / total);

    int atCount = countA + countT;
    feats.push_back(atCount / total);

    return feats;
}

double sigmoid(double x) {
    return 1.0 / (1.0 + exp(-x));
}

double sigmoidDeriv(double y) {
    return y * (1.0 - y);
}

struct TinyNet {
    vector<vector<double>> w1;
    vector<double> b1;
    vector<double> w2;
    double b2;
    int inputSize;
    int hiddenSize;
};

TinyNet initNet(int inputSize, int hiddenSize) {
    TinyNet net;
    net.inputSize = inputSize;
    net.hiddenSize = hiddenSize;

    srand(time(0));

    for (int i = 0; i < hiddenSize; i++) {
        vector<double> row;
        for (int j = 0; j < inputSize; j++) {
            double r = ((double) rand() / RAND_MAX) * 0.5 - 0.25;
            row.push_back(r);
        }
        net.w1.push_back(row);
        net.b1.push_back(0.0);
    }

    for (int i = 0; i < hiddenSize; i++) {
        double r = ((double) rand() / RAND_MAX) * 0.5 - 0.25;
        net.w2.push_back(r);
    }
    net.b2 = 0.0;

    return net;
}

double forwardPass(TinyNet& net, vector<double>& input, vector<double>& hiddenOut) {
    hiddenOut.clear();
    for (int i = 0; i < net.hiddenSize; i++) {
        double sum = net.b1[i];
        for (int j = 0; j < net.inputSize; j++) {
            sum += net.w1[i][j] * input[j];
        }
        hiddenOut.push_back(sigmoid(sum));
    }

    double outSum = net.b2;
    for (int i = 0; i < net.hiddenSize; i++) {
        outSum += net.w2[i] * hiddenOut[i];
    }

    return sigmoid(outSum);
}

void trainStep(TinyNet& net, vector<double>& input, double target, double lr) {
    vector<double> hiddenOut;
    double output = forwardPass(net, input, hiddenOut);

    double outError = (target - output) * sigmoidDeriv(output);

    vector<double> hiddenErrors;
    for (int i = 0; i < net.hiddenSize; i++) {
        double err = outError * net.w2[i] * sigmoidDeriv(hiddenOut[i]);
        hiddenErrors.push_back(err);
    }

    for (int i = 0; i < net.hiddenSize; i++) {
        net.w2[i] += lr * outError * hiddenOut[i];
    }
    net.b2 += lr * outError;

    for (int i = 0; i < net.hiddenSize; i++) {
        for (int j = 0; j < net.inputSize; j++) {
            net.w1[i][j] += lr * hiddenErrors[i] * input[j];
        }
        net.b1[i] += lr * hiddenErrors[i];
    }
}

void bubbleSortScores(vector<double>& scores, vector<int>& indices) {
    int n = scores.size();
    for (int i = 0; i < n - 1; i++) {
        for (int j = 0; j < n - i - 1; j++) {
            if (scores[j] > scores[j+1]) {
                double tmp = scores[j];
                scores[j] = scores[j+1];
                scores[j+1] = tmp;

                int tmpIdx = indices[j];
                indices[j] = indices[j+1];
                indices[j+1] = tmpIdx;
            }
        }
    }
}

void writeCoordsToFile(vector<vector<double>>& coords, string path) {
    ofstream out(path);
    out << "# x y z coordinates generated from step parameters\n";
    for (int i = 0; i < coords.size(); i++) {
        out << coords[i][0] << " " << coords[i][1] << " " << coords[i][2] << "\n";
    }
    out.close();
}

void writePdbLikeFile(vector<vector<double>>& coords, string seq, string path) {
    ofstream out(path);
    for (int i = 0; i < coords.size(); i++) {
        char base = (i < seq.size()) ? seq[i] : 'N';
        out << "ATOM  ";
        out << (i+1);
        out << "  P   ";
        out << base;
        out << "   A";
        out << (i+1);
        out << "    ";
        out << coords[i][0] << " " << coords[i][1] << " " << coords[i][2];
        out << "  1.00  0.00\n";
    }
    out.close();
}

int main(int argc, char** argv) {

    loadStepTable();

    string inputPath = "sample_sequence.fasta";
    if (argc > 1) {
        inputPath = argv[1];
    }

    string seq = readSequenceFromFile(inputPath);

    if (seq.size() == 0) {
        cout << "no sequence loaded, generating a random one instead" << endl;
        srand(time(0));
        string bases = "ACGT";
        for (int i = 0; i < 200; i++) {
            seq += bases[rand() % 4];
        }
    }

    if (!validateSequence(seq)) {
        cout << "sequence failed validation, exiting" << endl;
        return 1;
    }

    cout << "loaded sequence of length " << seq.size() << endl;

    vector<vector<double>> coords = buildCoordinates(seq);

    cout << "built " << coords.size() << " 3d coordinate points" << endl;

    writeCoordsToFile(coords, "output_coords.xyz");
    writePdbLikeFile(coords, seq, "output_structure.pdb");

    cout << "wrote coordinate files" << endl;

    vector<double> curvatures;
    for (int i = 0; i < coords.size(); i++) {
        double c = computeCurvatureAt(coords, i);
        curvatures.push_back(c);
    }

    double totalCurve = 0;
    for (int i = 0; i < curvatures.size(); i++) {
        totalCurve = totalCurve + curvatures[i];
    }
    double avgCurve = totalCurve / curvatures.size();

    cout << "average local curvature: " << avgCurve << endl;

    // building a tiny toy net to predict bendability, trained on curvature we already computed
    // this is circular obviously (features come from the same seq we derived curvature from)
    // but it was more about seeing if the pipeline worked end to end than getting a real predictive model
    int windowSize = 8;
    int inputFeatureCount = 6;
    int hiddenSize = 5;

    TinyNet net = initNet(inputFeatureCount, hiddenSize);

    vector<vector<double>> trainInputs;
    vector<double> trainTargets;

    for (int i = 0; i + windowSize < seq.size(); i++) {
        vector<double> feats = extractFeatures(seq, i, windowSize);
        trainInputs.push_back(feats);

        double curveVal = 0;
        int count = 0;
        for (int k = i; k < i + windowSize && k < curvatures.size(); k++) {
            curveVal += curvatures[k];
            count++;
        }
        if (count > 0) curveVal = curveVal / count;

        double normalizedTarget = curveVal / 3.14159265;
        if (normalizedTarget > 1.0) normalizedTarget = 1.0;
        trainTargets.push_back(normalizedTarget);
    }

    cout << "training samples: " << trainInputs.size() << endl;

    int epochs = 300;
    double learningRate = 0.05;

    for (int e = 0; e < epochs; e++) {
        double epochLoss = 0;
        for (int i = 0; i < trainInputs.size(); i++) {
            vector<double> hiddenOut;
            double pred = forwardPass(net, trainInputs[i], hiddenOut);
            double err = trainTargets[i] - pred;
            epochLoss += err * err;

            trainStep(net, trainInputs[i], trainTargets[i], learningRate);
        }
        epochLoss = epochLoss / trainInputs.size();

        if (e % 50 == 0) {
            cout << "epoch " << e << " loss " << epochLoss << endl;
        }
    }

    cout << "training done" << endl;

    vector<double> predictions;
    for (int i = 0; i < trainInputs.size(); i++) {
        vector<double> hiddenOut;
        double pred = forwardPass(net, trainInputs[i], hiddenOut);
        predictions.push_back(pred);
    }

    vector<int> idxList;
    for (int i = 0; i < predictions.size(); i++) {
        idxList.push_back(i);
    }
    vector<double> predsCopy = predictions;
    bubbleSortScores(predsCopy, idxList);

    cout << "top 5 predicted bendability windows:" << endl;
    int shown = 0;
    for (int i = predsCopy.size() - 1; i >= 0 && shown < 5; i--) {
        cout << "window start " << idxList[i] << " score " << predsCopy[i] << endl;
        shown++;
    }

    ofstream predOut("predictions.txt");
    for (int i = 0; i < predictions.size(); i++) {
        predOut << i << " " << predictions[i] << " " << trainTargets[i] << "\n";
    }
    predOut.close();

    cout << "wrote predictions.txt" << endl;
    cout << "done" << endl;

    return 0;
}
