import torch
import pandas as pd
from config import Config
from snp_lineage_dl import SNPEncoder, LineageClassifier, load_model
import os
import glob
import numpy as np

class LineagePredicter:
    def __init__(self, model_path=None, device=None):
        """
        初始化预测器
        
        参数:
        model_path: 模型文件路径，如果为None则使用最新的模型
        device: 计算设备，如果为None则自动选择
        """
        # 设置设备
        if device is None:
            self.device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
        else:
            self.device = device
            
        # 加载模型和编码器
        self.load_model(model_path)
        
    def load_model(self, model_path=None):
        """加载模型和相关组件"""
        loaded = load_model(model_path, self.device)
        self.model = loaded['model']
        self.label_encoder = loaded['label_encoder']
        self.snp_encoder = loaded['snp_encoder']
        self.config = loaded['config']
        
        print(f"Model loaded with accuracy: {loaded['val_acc']:.2f}%")
        
    @staticmethod
    def format_lineage(lineage):
        """格式化支系名称"""
        try:
            # 如果是纯数字的支系名称
            if str(lineage).replace('.', '').isdigit():
                # 分割整数部分和小数部分
                parts = str(lineage).split('.')
                # 整数部分补零到4位
                main_part = parts[0].zfill(4)
                # 如果有小数部分，补零到4位
                if len(parts) > 1:
                    decimal_part = parts[1].ljust(4, '0')  # 用0补齐到4位
                    return f"{main_part}.{decimal_part}"
                return main_part
            return str(lineage)
        except:
            return str(lineage)
    
    def predict_single(self, snp_list):
        """预测单个序列的支系"""
        self.model.eval()
        
        # 编码输入的SNP列表
        encoded_snp = self.snp_encoder.encode_snp_list(snp_list)
        # 转换为PyTorch张量并调整维度
        x = torch.FloatTensor(encoded_snp).unsqueeze(0).permute(0, 2, 1).to(self.device)
        
        with torch.no_grad():
            outputs, _ = self.model(x)
            probabilities = torch.softmax(outputs, dim=1)
            confidence, predicted = torch.max(probabilities, 1)
            predicted_lineage = self.format_lineage(
                self.label_encoder.inverse_transform(predicted.cpu().numpy())[0]
            )
            confidence = confidence.item()
        
        return {
            'lineage': predicted_lineage,
            'confidence': confidence,
            'probabilities': probabilities[0].cpu().numpy()
        }
    
    def predict_batch(self, snp_lists, batch_size=32):
        """批量预测多个序列的支系"""
        self.model.eval()
        results = []
        
        # 编码所有SNP列表并转换为numpy数组
        encoded_snps = np.array([self.snp_encoder.encode_snp_list(snp_list) for snp_list in snp_lists])
        
        # 批量处理
        for i in range(0, len(encoded_snps), batch_size):
            batch = encoded_snps[i:i + batch_size]
            batch_tensor = torch.from_numpy(batch).float().permute(0, 2, 1).to(self.device)
            
            with torch.no_grad():
                outputs, _ = self.model(batch_tensor)
                probabilities = torch.softmax(outputs, dim=1)
                confidence, predicted = torch.max(probabilities, 1)
                predicted_lineages = [
                    self.format_lineage(x) 
                    for x in self.label_encoder.inverse_transform(predicted.cpu().numpy())
                ]
                
                for j in range(len(batch)):
                    results.append({
                        'lineage': predicted_lineages[j],
                        'confidence': confidence[j].item(),
                        'probabilities': probabilities[j].cpu().numpy()
                    })
        
        return results
    
    def predict_from_file(self, mutation_file, sequence_file=None):
        """从文件预测支系"""
        # 读取突变数据
        mutations = pd.read_csv(mutation_file, sep='\t', names=['col1', 'col2', 'col3'])
        mutations['col3'] = mutations['col3'].fillna('').str.split(';')
        
        if sequence_file:
            # 如果提供了序列文件，只预测指定的序列
            sequences = pd.read_csv(sequence_file)['sequence']
            sequence_snp_dict = {seq: mutations[mutations['col2'] == seq]['col3'].iloc[0] 
                               for seq in sequences if any(mutations['col2'] == seq)}
        else:
            # 否则预测所有序列
            sequence_snp_dict = dict(zip(mutations['col2'], mutations['col3']))
        
        # 批量预测
        results = {}
        snp_lists = list(sequence_snp_dict.values())
        predictions = self.predict_batch(snp_lists)
        
        # 整理结果
        for (seq_id, _), pred in zip(sequence_snp_dict.items(), predictions):
            results[seq_id] = pred
        
        return results

def main():
    """交互式预测"""
    # 创建预测器
    predicter = LineagePredicter()
    
    while True:
        print("\n=== SARS-CoV-2 Lineage Predicter ===")
        print("1. 预测单个序列")
        print("2. 预测多个序列")
        print("3. 从文件预测")
        print("4. 退出")
        
        choice = input("\n请选择操作模式 (1-4): ")
        
        if choice == '1':
            # 单个序列预测
            print("\n请输入SNP列表 (每个SNP用分号分隔，例如: SNP1;SNP2;Deletion1)")
            snp_input = input("SNP列表: ")
            snp_list = [snp.strip() for snp in snp_input.split(';') if snp.strip()]
            
            if not snp_list:
                print("错误：SNP列表为空")
                continue
            
            result = predicter.predict_single(snp_list)
            print("\n预测结果:")
            print(f"支系: {result['lineage']}")
            print(f"置信度: {result['confidence']:.2f}")
            
        elif choice == '2':
            # 多个序列预测
            sequences = []
            print("\n请逐个输入序列的SNP列表")
            print("(每个SNP用分号分隔，输入空行结束)")
            
            while True:
                snp_input = input("\nSNP列表 (或直接回车结束): ")
                if not snp_input.strip():
                    break
                    
                snp_list = [snp.strip() for snp in snp_input.split(';') if snp.strip()]
                if snp_list:
                    sequences.append(snp_list)
            
            if not sequences:
                print("错误：没有输入任何序列")
                continue
            
            results = predicter.predict_batch(sequences)
            print("\n预测结果:")
            for i, result in enumerate(results, 1):
                print(f"\n序列 {i}:")
                print(f"支系: {result['lineage']}")
                print(f"置信度: {result['confidence']:.2f}")
            
        elif choice == '3':
            # 从文件预测
            mutation_file = input("\n请输入突变文件路径: ")
            sequence_file = input("请输入序列文件路径 (可选，直接回车跳过): ").strip()
            
            if not os.path.exists(mutation_file):
                print("错误：突变文件不存在")
                continue
                
            if sequence_file and not os.path.exists(sequence_file):
                print("错误：序列文件不存在")
                continue
            
            try:
                results = predicter.predict_from_file(
                    mutation_file=mutation_file,
                    sequence_file=sequence_file if sequence_file else None
                )
                
                print("\n预测结果:")
                for seq_id, pred in results.items():
                    print(f"\n序列 ID: {seq_id}")
                    print(f"支系: {pred['lineage']}")
                    print(f"置信度: {pred['confidence']:.2f}")
                    
            except Exception as e:
                print(f"错误：预测过程中出现异常 - {str(e)}")
            
        elif choice == '4':
            print("\n感谢使用！再见！")
            break
            
        else:
            print("\n无效的选择，请重试")
        
        # 每次操作后询问是否继续
        if choice != '4':
            continue_choice = input("\n是否继续使用？(y/n): ")
            if continue_choice.lower() != 'y':
                print("\n感谢使用！再见！")
                break

if __name__ == '__main__':
    main() 
